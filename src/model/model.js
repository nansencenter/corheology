// Lagrangian sea-ice model: the mesh nodes move with the ice.
//
// Notation, used throughout the code:
//   c   ice concentration, 0..1 (per triangle)
//   h   effective thickness = ice volume per unit area, m (per triangle);
//       h × area is the ice volume, which the model conserves
//   h / c   slab thickness: thickness of the ice itself, m
//   u, v    velocity of the nodes, m/s
//
// One time step:
//   1. geometry of the current mesh (areas, shape-function gradients)
//   2. strain rate -> rheology -> stress -> nodal internal force   (numerics + rheology)
//   3. node velocities from the momentum equation                  (physics)
//   4. nodes move; closed-boundary (land) nodes stay fixed
//   5. ice area and volume are conserved per element: c, h scale with 1/area,
//      c is capped at 1 (extra volume piles up as thicker ice)
//   6. triangles whose centre has left the domain through an open boundary are
//      removed, with their ice ("exported")
//   7. if triangles have become too small, too large or too thin, the mesh is
//      repaired locally (mesh/remesh.js), moving ice conservatively
//
// Free drift has no stress to stop ice pushing into the coast, so step 4 also
// stops nodes that would make ice in a triangle thicker than `maxPile`, or
// turn a triangle inside out. A real rheology (BBM) provides this resistance.

import { geometry, strainRate, internalForce, lump } from '../numerics/fem.js';
import { solveVelocity, PHYSICS } from '../physics/momentum.js';
import { CLOSED } from '../mesh/generate.js';
import { remesh, needsRemesh, REMESH_DEFAULTS } from '../mesh/remesh.js';

const H_FLOOR = 0.01;   // m: open-water triangles still carry a little mass so they move along
const C_FLOOR = 0.01;   // and feel some drag; their ice stays zero

export function createModel(mesh, ice, inside, rheology, opts = {}) {
  const N = mesh.x.length, ne = mesh.tri.length / 3;
  const s = {
    x: Float64Array.from(mesh.x), y: Float64Array.from(mesh.y),
    u: new Float64Array(N), v: new Float64Array(N),
    fixed: Uint8Array.from(mesh.bnd, b => (b === CLOSED ? 1 : 0)),
    tri: Uint32Array.from(mesh.tri),
    c: Float64Array.from(ice.c), h: Float64Array.from(ice.h),
    time: 0,
    exported: { area: 0, volume: 0 },
    remeshing: { passes: 0, collapses: 0, splits: 0, flips: 0, trims: 0 },
  };
  s.g = alloc(ne);
  s.buf = buffers(N, ne);
  geometry(s.x, s.y, s.tri, s.g);
  s.rheology = rheology;
  s.rstate = rheology.createState(ne, opts.params ?? {});
  let maxPile = opts.maxPile ?? 20;                   // m
  const hRes = opts.h ?? mesh.h ?? 50e3;              // mesh resolution, m
  const minArea = 0.01 * hRes * hRes * Math.sqrt(3) / 4;
  let remeshOpts = { ...REMESH_DEFAULTS, ...opts.remesh }, remeshOn = opts.remeshOn ?? true;
  let quietSteps = 0;                                 // back-off after a pass that changed nothing

  function alloc(n) {
    return { area: new Float64Array(n), nx: new Float64Array(3 * n), ny: new Float64Array(3 * n) };
  }

  // work arrays, reused every step (reallocated only when triangles are removed)
  function buffers(nn, ne) {
    const F = n => new Float64Array(n);
    return {
      exx: F(ne), eyy: F(ne), exy: F(ne), sxx: F(ne), syy: F(ne), sxy: F(ne), oldArea: F(ne),
      fx: F(nn), fy: F(nn), mass: F(nn), iceArea: F(nn), ox: F(nn), oy: F(nn),
      gone: new Uint8Array(ne),
    };
  }

  function step(dt, forcing, params) {
    const { x, y, u, v, tri, g, c, h, buf } = s;
    const nn = x.length, ne = tri.length / 3;
    const { fx, fy, mass, iceArea, ox, oy, oldArea, gone } = buf;

    // 1-2. stress and internal force
    geometry(x, y, tri, g);
    const ctx = {
      ne, dt, p: params, state: s.rstate, h, c, area: g.area,
      exx: buf.exx, eyy: buf.eyy, exy: buf.exy, sxx: buf.sxx, syy: buf.syy, sxy: buf.sxy,
    };
    strainRate(u, v, tri, g, ctx.exx, ctx.eyy, ctx.exy);
    s.rheology.stress(ctx);
    fx.fill(0); fy.fill(0);
    internalForce(tri, g, h, ctx.sxx, ctx.syy, ctx.sxy, fx, fy);

    // 3. velocities
    lump(tri, g.area, h, mass, H_FLOOR);
    for (let i = 0; i < nn; i++) mass[i] *= PHYSICS.rhoIce;
    lump(tri, g.area, c, iceArea, C_FLOOR);
    solveVelocity({ x, y, u, v, mass, iceArea, fx, fy, fixed: s.fixed }, forcing, dt);

    // 4. move nodes, stopping those that would invert a triangle or pile its ice
    //    up beyond maxPile
    ox.set(x); oy.set(y);
    for (let i = 0; i < nn; i++) { x[i] += u[i] * dt; y[i] += v[i] * dt; }
    for (let it = 0; it < 20; it++) {
      let bad = 0;
      for (let e = 0; e < ne; e++) {
        const a = tri[3 * e], b = tri[3 * e + 1], d = tri[3 * e + 2];
        const A = ((x[b] - x[a]) * (y[d] - y[a]) - (x[d] - x[a]) * (y[b] - y[a])) / 2;
        if (A > minArea) {
          const r = g.area[e] / A;                    // > 1: compressed
          if (r <= 1 || !(c[e] > 0)) continue;
          const before = h[e] / c[e], after = h[e] * r / Math.min(1, c[e] * r);
          if (after <= maxPile || after <= before) continue;
        }
        for (let k = 0; k < 3; k++) {
          const i = tri[3 * e + k];
          if (x[i] !== ox[i] || y[i] !== oy[i]) { x[i] = ox[i]; y[i] = oy[i]; u[i] = 0; v[i] = 0; bad++; }
        }
      }
      if (!bad) break;
    }

    // 5. conserve ice area and volume per element
    oldArea.set(g.area);
    geometry(x, y, tri, g);
    for (let e = 0; e < ne; e++) {
      const r = oldArea[e] / g.area[e];
      c[e] = Math.min(1, c[e] * r);
      h[e] *= r;
    }

    // 6. open boundary: drop triangles whose centre left the domain
    let nGone = 0;
    for (let e = 0; e < ne; e++) {
      const a = tri[3 * e], b = tri[3 * e + 1], d = tri[3 * e + 2];
      gone[e] = inside((x[a] + x[b] + x[d]) / 3, (y[a] + y[b] + y[d]) / 3) ? 0 : 1;
      if (gone[e]) {
        nGone++;
        s.exported.area += c[e] * g.area[e]; s.exported.volume += h[e] * g.area[e];
      }
    }
    if (nGone) {
      const keep = [];
      for (let e = 0; e < ne; e++) if (!gone[e]) keep.push(e);
      removeElements(keep);
    }

    // 7. remeshing
    if (remeshOn && --quietSteps < 0 && (quietSteps = remeshOpts.every - 1, true) && needsRemesh(s.x, s.y, s.tri, s.fixed, hRes, remeshOpts)) {
      const r = remesh({ x: s.x, y: s.y, u: s.u, v: s.v, fixed: s.fixed, tri: s.tri,
        fields: { c: s.c, h: s.h, ...s.rstate } }, hRes, remeshOpts);
      const { collapses, splits, flips, trims } = r.stats;
      s.remeshing.passes++;
      s.remeshing.collapses += collapses; s.remeshing.splits += splits;
      s.remeshing.flips += flips; s.remeshing.trims += trims;
      if (collapses + splits + flips + trims === 0) quietSteps = 4 * remeshOpts.every; // nothing fixable now
      else {
        Object.assign(s, { x: r.x, y: r.y, u: r.u, v: r.v, fixed: r.fixed, tri: r.tri, c: r.fields.c, h: r.fields.h });
        for (const k of Object.keys(s.rstate)) s.rstate[k] = r.fields[k];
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
    if (o.remesh) { remeshOpts = { ...REMESH_DEFAULTS, ...o.remesh }; quietSteps = 0; }
  }

  function removeElements(keep) {
    const pick = arr => Float64Array.from(keep, e => arr[e]);
    s.c = pick(s.c); s.h = pick(s.h);
    for (const [k, arr] of Object.entries(s.rstate))
      s.rstate[k] = arr.constructor.from(keep, e => arr[e]);
    const tri = new Uint32Array(3 * keep.length);
    keep.forEach((e, k) => tri.set(s.tri.subarray(3 * e, 3 * e + 3), 3 * k));
    // drop nodes no longer used
    const used = new Int32Array(s.x.length).fill(-1);
    let n = 0;
    for (const i of tri) if (used[i] < 0) used[i] = 0;
    for (let i = 0; i < used.length; i++) if (used[i] === 0) used[i] = n++;
    for (let k = 0; k < tri.length; k++) tri[k] = used[tri[k]];
    for (const key of ['x', 'y', 'u', 'v', 'fixed']) {
      const arr = s[key], out = new arr.constructor(n);
      for (let i = 0; i < used.length; i++) if (used[i] >= 0) out[used[i]] = arr[i];
      s[key] = out;
    }
    s.tri = tri;
    s.g = alloc(keep.length);
    s.buf = buffers(n, keep.length);
    geometry(s.x, s.y, s.tri, s.g);
  }

  function setRheology(r, params) {
    s.rheology = r;
    s.rstate = r.createState(s.tri.length / 3, params);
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
      nodes: s.x.length, triangles: s.tri.length / 3, remeshing: { ...s.remeshing },
    };
  }

  return { state: s, step, stats, setRheology, setOptions };
}
