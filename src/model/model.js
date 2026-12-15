// Lagrangian sea-ice model: the mesh nodes move with the ice.
//
// Notation, used throughout the code:
//   c   ice concentration, 0..1 (per triangle)
//   h   effective thickness = ice volume per unit area, m (per triangle);
//       h × area is the ice volume, which the model conserves
//   h / c   slab thickness: thickness of the ice itself, m; the node mass is
//           the slab mass ρ h/c per unit area, as in neXtSIM (see
//           physics/momentum.js)
//   u, v    velocity of the nodes, m/s: the mean over the sub-steps of the
//           last step, which moved them (and gives the deformation shown)
//   us, vs  the solver's velocity after the last sub-step, where the next
//           step's sub-steps start; it rings with elastic waves, the mean
//           mostly does not
//
// One time step dt:
//   1. geometry of the current mesh (areas, shape-function gradients), node
//      slab mass and lumped area, Coriolis parameter per node; open-water
//      nodes (no ice around) start at rest
//   2-3. N sub-steps of dt / N, on the fixed mesh (N = 1 for free drift; stiff
//      rheologies such as BBM ask for many):
//        strain rate -> rheology -> stress -> nodal internal force (numerics + rheology)
//        node velocities from the momentum equation, ice nodes only (physics)
//      the mean velocity over the sub-steps is kept; then open-water nodes
//      get velocities smoothed out from the ice
//   4. nodes move by mean velocity × dt (the sum of the sub-step moves, as
//      neXtSIM, but with the mesh geometry updated once per step);
//      closed-boundary (land) nodes stay fixed
//   5. ice area and volume are conserved per element: c, h scale with 1/area,
//      c is capped at 1 (extra volume piles up as thicker ice); the stress
//      (rheology state sxx, syy, sxy) scales the same way, as in the neXtSIM
//      code
//   6. every `exportEvery` steps, triangles whose centre has left the domain
//      through an open boundary are removed, with their ice ("exported")
//   7. if triangles have become too small, too large or too thin, the mesh is
//      repaired locally (mesh/remesh.js), moving ice conservatively
//
// Free drift has no stress to stop ice pushing into the coast, so for
// rheologies that set `pileGuard` step 4 also stops nodes that would make ice
// in a triangle thicker than `maxPile`. For all rheologies it stops nodes that
// would turn a triangle inside out. A real rheology (BBM) resists pile-up itself.

import { geometry, strainRate, nodeNeighbours } from '../numerics/fem.js';
import { coriolis, fillOpenWater, PHYSICS, MIN_SLAB } from '../physics/momentum.js';
import { CLOSED } from '../mesh/generate.js';
import { remesh, needsRemesh, REMESH_DEFAULTS } from '../mesh/remesh.js';
import { spatialOrder, applyOrder } from '../mesh/order.js';
import { runSubsteps } from './substep.js';
import { shared } from './pool.js';
import { RHEOLOGIES } from '../rheology/index.js';

const MAX_SUBSTEPS = 5000;
// Rounds of neighbour averaging that carry ice velocities into open water (neXtSIM: 50)
const OPEN_WATER_PASSES = 50;
// Threads are used only when a step has at least this much work (triangles ×
// sub-steps): below it, starting the threads costs more than it saves.
const PARALLEL_WORK = 2e5;

export function createModel(mesh, ice, inside, rheology, opts = {}) {
  const N = mesh.x.length, ne = mesh.tri.length / 3;
  const s = {
    x: Float64Array.from(mesh.x), y: Float64Array.from(mesh.y),
    u: new Float64Array(N), v: new Float64Array(N), us: new Float64Array(N), vs: new Float64Array(N),
    fixed: Uint8Array.from(mesh.bnd, b => (b === CLOSED ? 1 : 0)),
    tri: Uint32Array.from(mesh.tri),
    c: Float64Array.from(ice.c), h: Float64Array.from(ice.h),
    time: 0,
    exported: { area: 0, volume: 0 },
    remeshing: { passes: 0, collapses: 0, splits: 0, flips: 0, trims: 0 },
  };
  s.rheology = rheology;
  s.rstate = rheology.createState(ne, opts.params ?? {});
  renumber();
  s.g = alloc(ne);
  s.buf = buffers(N, ne);
  geometry(s.x, s.y, s.tri, s.g);
  let maxPile = opts.maxPile ?? 20;                   // m
  const hRes = opts.h ?? mesh.h ?? 50e3;              // mesh resolution, m
  // resolution as neXtSIM measures it, for the size effect on ice strength:
  // √(mean triangle area) of the initial mesh, m (≈ 0.65 × the edge length)
  let meshArea = 0;
  for (let e = 0; e < ne; e++) meshArea += s.g.area[e];
  const res = Math.sqrt(meshArea / ne);
  const minArea = 0.01 * hRes * hRes * Math.sqrt(3) / 4;
  let remeshOpts = { ...REMESH_DEFAULTS, ...opts.remesh }, remeshOn = opts.remeshOn ?? true;
  let quietSteps = 0;                                 // back-off after a pass that changed nothing
  // Open-boundary check interval, steps. Ice moves < 1 km per step, so a
  // triangle may drift a few km past the open boundary before it is removed;
  // out there it only feels wind and water, like the ice it left.
  let exportEvery = opts.exportEvery ?? 4, exportIn = 0;

  // Number nodes and triangles along a space-filling curve (mesh/order.js),
  // so that the element loops read memory in order. Speed only.
  function renumber() {
    applyOrder(spatialOrder(s.x, s.y, s.tri), s.tri,
      [s.x, s.y, s.u, s.v, s.us, s.vs, s.fixed], [s.c, s.h, ...Object.values(s.rstate)]);
  }

  function alloc(n) {
    return { area: new Float64Array(n), nx: new Float64Array(3 * n), ny: new Float64Array(3 * n) };
  }

  // work arrays, reused every step (reallocated only after remeshing;
  // removing triangles shrinks them in place, see removeElements)
  function buffers(nn, ne) {
    const F = n => new Float64Array(n);
    return {
      exx: F(ne), eyy: F(ne), exy: F(ne), sxx: F(ne), syy: F(ne), sxy: F(ne), oldArea: F(ne),
      hm: F(ne), alt: F(ne), size: F(ne),
      fx: F(nn), fy: F(nn), mass: F(nn), rarea: F(nn), cor: F(nn), ox: F(nn), oy: F(nn),
      tmp: F(2 * nn), gone: new Uint8Array(ne), used: new Int32Array(nn),
    };
  }
  const NODE_BUF = ['fx', 'fy', 'mass', 'rarea', 'cor', 'ox', 'oy', 'used'];
  let nb = null, nbTri = null;                        // node neighbours, and the mesh they are for
  let substeps = 1;                                   // sub-steps used in the last step
  const work = {};                                    // rheology scratch memory (see prepare)
  let pool = null, threads = 1;                       // thread pool (pool.js), threads used last step

  // Use a thread pool (pool.js) for the sub-steps, or none (null).
  function setPool(p) { pool = p; }

  // Move the arrays the threads use into shared memory. Only arrays that are
  // not shared yet are copied: after remeshing, or at the first threaded step.
  function share(to = shared) {
    for (const k of ['u', 'v', 'us', 'vs', 'fixed', 'tri', 'c', 'h']) s[k] = to(s[k]);
    for (const k of ['area', 'nx', 'ny']) s.g[k] = to(s.g[k]);
    for (const k of Object.keys(s.buf)) s.buf[k] = to(s.buf[k]);
    for (const k of Object.keys(s.rstate)) s.rstate[k] = to(s.rstate[k]);
  }

  function step(dt, forcing, params) {
    if (pool && !pool.broken) share();
    const { x, y, u, v, us, vs, tri, g, c, h, buf } = s;
    const nn = x.length, ne = tri.length / 3;
    const { fx, fy, mass, rarea, cor, ox, oy, oldArea, gone, hm } = buf;

    // 1. geometry, and node quantities that stay fixed during the sub-steps:
    //    slab mass per unit area (area-weighted mean of ρ h/c over the
    //    surrounding triangles) and reciprocal lumped area 3 / Σ area
    geometry(x, y, tri, g);
    mass.fill(0); rarea.fill(0);
    for (let e = 0; e < ne; e++) {
      const A = g.area[e], m = c[e] > 0 ? PHYSICS.rhoIce * h[e] / c[e] * A : 0;
      for (let k = 0; k < 3; k++) { const i = tri[3 * e + k]; mass[i] += m; rarea[i] += A; }
    }
    for (let i = 0; i < nn; i++) {
      mass[i] /= rarea[i]; rarea[i] = 3 / rarea[i];
      if (mass[i] === 0) { us[i] = 0; vs[i] = 0; }    // open water: filled in after the sub-steps
    }
    coriolis(x, y, cor);
    // per triangle, the lightest of its nodes as a slab thickness (mass / ρ,
    // at least MIN_SLAB): the rheology's stability limit depends on it
    const mMin = PHYSICS.rhoIce * MIN_SLAB;
    for (let e = 0; e < ne; e++)
      hm[e] = Math.max(mMin, Math.min(mass[tri[3 * e]], mass[tri[3 * e + 1]], mass[tri[3 * e + 2]])) / PHYSICS.rhoIce;

    // sizes of each triangle, for the rheology: mean edge length (its Δx, as
    // neXtSIM's M_delta_x, e.g. for the damage time scale) and smallest
    // altitude (2 × area / longest edge: the distance a wave must cross, for
    // the sub-step limit)
    const { alt, size } = buf;
    for (let e = 0; e < ne; e++) {
      const a = tri[3 * e], b = tri[3 * e + 1], d = tri[3 * e + 2];
      const l1 = Math.sqrt((x[b] - x[a]) ** 2 + (y[b] - y[a]) ** 2);
      const l2 = Math.sqrt((x[d] - x[b]) ** 2 + (y[d] - y[b]) ** 2);
      const l3 = Math.sqrt((x[a] - x[d]) ** 2 + (y[a] - y[d]) ** 2);
      size[e] = (l1 + l2 + l3) / 3;
      alt[e] = 2 * g.area[e] / Math.max(l1, l2, l3);
    }

    // 2-3. sub-steps: stress, internal force, velocities
    const rh = s.rheology;
    if (rh.substeps) {
      const n = rh.substeps({ dt, p: params, dx: hRes, res, ne, alt, size, hm, c, h, state: s.rstate });
      substeps = Math.min(MAX_SUBSTEPS, Math.max(1, Math.ceil(n)));
    } else substeps = 1;
    const job = {
      K: 1, eSplit: Int32Array.of(0, ne), nSplit: Int32Array.of(0, nn),
      tri, nx: g.nx, ny: g.ny, area: g.area, size, c, h,
      u: us, v: vs, um: u, vm: v, mass, rarea, cor, fixed: s.fixed, fx, fy,
      exx: buf.exx, eyy: buf.eyy, exy: buf.exy, sxx: buf.sxx, syy: buf.syy, sxy: buf.sxy,
      state: s.rstate, params, forcing, dx: hRes, res, dt, nsub: substeps, rheologyId: rh.id,
    };
    u.fill(0); v.fill(0);                             // the sub-steps add up their velocities here
    threads = 1;
    if (pool && !pool.broken && ne * substeps >= PARALLEL_WORK && RHEOLOGIES.find(r => r.id === rh.id) === rh) {
      try {
        pool.run(job, rh, work);
      } catch (err) {
        // the pool is closed; a helper may still be finishing a write, so
        // carry on with private copies of the arrays
        share(a => a.slice());
        throw err;
      }
      threads = pool.K;
    } else runSubsteps(job, 0, rh, work);
    if (nbTri !== tri) { nb = nodeNeighbours(tri, nn); nbTri = tri; }
    for (let i = 0; i < nn; i++) { u[i] /= substeps; v[i] /= substeps; }
    fillOpenWater(u, v, mass, s.fixed, nb, OPEN_WATER_PASSES, buf.tmp);
    for (let i = 0; i < nn; i++) if (mass[i] === 0) { us[i] = u[i]; vs[i] = v[i]; }

    // 4. move nodes, stopping those that would invert a triangle or (free
    //    drift) pile its ice up beyond maxPile
    const guard = !!rh.pileGuard;
    ox.set(x); oy.set(y);
    for (let i = 0; i < nn; i++) { x[i] += u[i] * dt; y[i] += v[i] * dt; }
    for (let it = 0; it < 20; it++) {
      let bad = 0;
      for (let e = 0; e < ne; e++) {
        const a = tri[3 * e], b = tri[3 * e + 1], d = tri[3 * e + 2];
        const A = ((x[b] - x[a]) * (y[d] - y[a]) - (x[d] - x[a]) * (y[b] - y[a])) / 2;
        if (A > minArea) {
          const r = g.area[e] / A;                    // > 1: compressed
          if (!guard || r <= 1 || !(c[e] > 0)) continue;
          const before = h[e] / c[e], after = h[e] * r / Math.min(1, c[e] * r);
          if (after <= maxPile || after <= before) continue;
        }
        for (let k = 0; k < 3; k++) {
          const i = tri[3 * e + k];
          if (x[i] !== ox[i] || y[i] !== oy[i]) { x[i] = ox[i]; y[i] = oy[i]; u[i] = v[i] = us[i] = vs[i] = 0; bad++; }
        }
      }
      if (!bad) break;
    }

    // 5. conserve ice area and volume per element; stress scales likewise
    //    (as in the neXtSIM code)
    oldArea.set(g.area);
    geometry(x, y, tri, g);
    const { sxx: Sxx, syy: Syy, sxy: Sxy } = s.rstate;
    const scaleStress = !!(Sxx && Syy && Sxy);
    for (let e = 0; e < ne; e++) {
      if (!(c[e] > 0)) continue;
      const r = oldArea[e] / g.area[e];
      c[e] = Math.min(1, c[e] * r);
      h[e] *= r;
      if (scaleStress) { Sxx[e] *= r; Syy[e] *= r; Sxy[e] *= r; }
    }

    // 6. open boundary: drop triangles whose centre left the domain
    if (--exportIn < 0) {
      exportIn = exportEvery - 1;
      let nGone = 0;
      for (let e = 0; e < ne; e++) {
        const a = tri[3 * e], b = tri[3 * e + 1], d = tri[3 * e + 2];
        gone[e] = inside((x[a] + x[b] + x[d]) / 3, (y[a] + y[b] + y[d]) / 3) ? 0 : 1;
        if (gone[e]) {
          nGone++;
          s.exported.area += c[e] * g.area[e]; s.exported.volume += h[e] * g.area[e];
        }
      }
      if (nGone) removeElements(gone);
    }

    // 7. remeshing
    if (remeshOn && --quietSteps < 0 && (quietSteps = remeshOpts.every - 1, true) && needsRemesh(s.x, s.y, s.tri, s.fixed, hRes, remeshOpts)) {
      const r = remesh({ x: s.x, y: s.y, u: s.u, v: s.v, us: s.us, vs: s.vs, fixed: s.fixed, tri: s.tri,
        fields: { c: s.c, h: s.h, ...s.rstate } }, hRes, remeshOpts);
      const { collapses, splits, flips, trims } = r.stats;
      s.remeshing.passes++;
      s.remeshing.collapses += collapses; s.remeshing.splits += splits;
      s.remeshing.flips += flips; s.remeshing.trims += trims;
      if (collapses + splits + flips + trims === 0) quietSteps = 4 * remeshOpts.every; // nothing fixable now
      else {
        Object.assign(s, { x: r.x, y: r.y, u: r.u, v: r.v, us: r.us, vs: r.vs, fixed: r.fixed, tri: r.tri, c: r.fields.c, h: r.fields.h });
        for (const k of Object.keys(s.rstate)) s.rstate[k] = r.fields[k];
        renumber();
        s.g = alloc(r.tri.length / 3);
        s.buf = buffers(r.x.length, r.tri.length / 3);
        geometry(s.x, s.y, s.tri, s.g);
      }
    }

    s.time += dt;
  }

  // settings that can change while the model runs
  function setOptions(o) {
    if (o.maxPile !== undefined) maxPile = o.maxPile;
    if (o.remeshOn !== undefined) remeshOn = o.remeshOn;
    if (o.exportEvery !== undefined) exportEvery = Math.max(1, o.exportEvery);
    if (o.remesh) { remeshOpts = { ...REMESH_DEFAULTS, ...o.remesh }; quietSteps = 0; }
  }

  // Remove the triangles flagged in `gone`, and the nodes no longer used.
  // Arrays are compacted in place (kept entries move to the front, order is
  // preserved) and then replaced by shorter views of the same memory, so
  // nothing is reallocated. The views stay valid until the next remeshing
  // pass, which builds new arrays.
  function removeElements(gone) {
    const ne = s.tri.length / 3, nn = s.x.length, { tri, g, buf } = s;
    const eArrays = [s.c, s.h, g.area, ...Object.values(s.rstate)];
    let k = 0;
    for (let e = 0; e < ne; e++) {
      if (gone[e]) continue;
      if (k !== e) {
        for (const arr of eArrays) arr[k] = arr[e];
        for (let j = 0; j < 3; j++) {
          tri[3 * k + j] = tri[3 * e + j];
          g.nx[3 * k + j] = g.nx[3 * e + j]; g.ny[3 * k + j] = g.ny[3 * e + j];
        }
      }
      k++;
    }
    // renumber nodes: used[i] = new index, or -1 if the node is no longer used
    const used = buf.used.fill(-1);
    for (let q = 0; q < 3 * k; q++) used[tri[q]] = 0;
    let n = 0;
    for (let i = 0; i < nn; i++) if (used[i] === 0) used[i] = n++;
    for (let q = 0; q < 3 * k; q++) tri[q] = used[tri[q]];
    const nArrays = [s.x, s.y, s.u, s.v, s.us, s.vs, s.fixed];
    for (let i = 0; i < nn; i++) {
      const j = used[i];
      if (j >= 0 && j !== i) for (const arr of nArrays) arr[j] = arr[i];
    }
    // shorter views
    s.c = s.c.subarray(0, k); s.h = s.h.subarray(0, k);
    for (const key of Object.keys(s.rstate)) s.rstate[key] = s.rstate[key].subarray(0, k);
    s.tri = tri.subarray(0, 3 * k);
    for (const key of ['x', 'y', 'u', 'v', 'us', 'vs', 'fixed']) s[key] = s[key].subarray(0, n);
    s.g = { area: g.area.subarray(0, k), nx: g.nx.subarray(0, 3 * k), ny: g.ny.subarray(0, 3 * k) };
    for (const key of Object.keys(buf))
      buf[key] = buf[key].subarray(0, NODE_BUF.includes(key) ? n : k);
  }

  function setRheology(r, params) {
    s.rheology = r;
    s.rstate = r.createState(s.tri.length / 3, params);
  }

  // Fields for display, per element (Float32Array):
  //   div    divergence ε̇11 + ε̇22, 1/s
  //   shear  maximum shear strain rate √((ε̇11 − ε̇22)² + 4 ε̇12²), 1/s
  //   sN     normal stress (σ11 + σ22)/2, Pa (negative = compression)
  //   tau    shear stress √(¼(σ11 − σ22)² + σ12²), Pa
  //   d      damage (if the rheology has it)
  // Strain rates come from the mean velocities of the last step (the motion
  // of the nodes), not from the ringing last sub-step; stress is the rheology's
  // last output.
  function fields() {
    const { u, v, tri, g, buf } = s, ne = tri.length / 3;
    const { exx, eyy, exy } = buf;
    const { sxx, syy, sxy } = s.rstate.sxx ? s.rstate : buf;   // rheology memory survives remeshing
    strainRate(u, v, tri, g, exx, eyy, exy);
    const out = { div: new Float32Array(ne), shear: new Float32Array(ne), sN: new Float32Array(ne), tau: new Float32Array(ne) };
    for (let e = 0; e < ne; e++) {
      out.div[e] = exx[e] + eyy[e];
      out.shear[e] = Math.sqrt((exx[e] - eyy[e]) ** 2 + 4 * exy[e] ** 2);
      out.sN[e] = 0.5 * (sxx[e] + syy[e]);
      out.tau[e] = Math.sqrt(0.25 * (sxx[e] - syy[e]) ** 2 + sxy[e] ** 2);
    }
    if (s.rstate.d) out.d = Float32Array.from(s.rstate.d);
    return out;
  }

  function stats() {
    const { g, c, h, u, v } = s;
    let area = 0, volume = 0, hmax = 0, vmax = 0, vsum = 0;   // hmax: largest effective thickness
    for (let e = 0; e < c.length; e++) {
      area += c[e] * g.area[e]; volume += h[e] * g.area[e];
      hmax = Math.max(hmax, h[e]);
    }
    for (let i = 0; i < u.length; i++) {
      const sp = Math.hypot(u[i], v[i]); vmax = Math.max(vmax, sp); vsum += sp;
    }
    return {
      time: s.time, area, volume, hmax, vmax, vmean: vsum / u.length, exported: s.exported,
      nodes: s.x.length, triangles: s.tri.length / 3, res, substeps, threads, remeshing: { ...s.remeshing },
    };
  }

  return { state: s, step, stats, fields, setRheology, setOptions, setPool };
}
