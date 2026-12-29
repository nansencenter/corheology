// Nodal scheme: everything is stored on the nodes. An alternative to the
// element scheme in model.js, with the same interface.
//
// Each node carries the ice of its Voronoi cell, the part of the domain closer
// to it than to any other node. The triangulation of the nodes is only a helper;
// its edges change where the nodes move past each other (mesh/voronoi.js). There
// is no remeshing: nodes are added where they are sparse and removed where they
// crowd (mesh/renode.js).
//
// Notation, per node:
//   a, V    ice area, m², and ice volume, m³, of the cell: what is stored.
//           Moving a node does not change them, so they are conserved.
//   A       area of the cell, m² (mesh.area)
//   c       concentration a / A, 0..1
//   h       effective thickness V / A, m, as everywhere in the model
//   V / a   slab thickness, m; ρ V / a is the node's mass per unit area
//   u, v    velocity, m/s: the mean over the sub-steps of the last step
//   us, vs  velocity after the last sub-step, where the next step starts (model.js)
//   rstate  the memory of the rheology, stress and damage: properties of the ice at the
//           node, not amounts. They move with the node, and mix, weighted by ice area,
//           where ice moves from one node to another
//
// The domain is fixed (mesh/outline.js). Outline nodes, on the coast and on the
// open boundary, never move and never hold ice; they are numbered first. Their
// cells are a strip of open water along the outline, half a cell wide.
//
// One time step dt:
//   1. velocities. With a rheology that has stress: N sub-steps of dt / N, at fixed
//      places (nodalsteps.js): strain rate of the cells -> stress -> force on the nodes,
//      with a damping of motion that zigzags from node to node (numerics/cells.js) ->
//      velocities from the momentum equation (physics/momentum.js). They can be shared
//      between threads (pool.js). Free drift needs the momentum equation
//      only, once. Velocities of nodes without ice are smoothed out from the ice, as in
//      the element scheme. The stress then scales with 1 / area, as c and h do, with the
//      change of area that the divergence gives
//   2. nodes move. At the coast they stop, at a small distance (outline.js, GAP);
//      at the open boundary they leave the domain with their ice ("exported")
//   3. triangulation and cell areas at the new places. Nothing stops ice squeezing
//      into the coast in free drift, so nodes whose slab thickness would exceed
//      `maxPile` go back to where they were, with their neighbours
//   4. neighbouring cells exchange ice (mesh/exchange.js). Where nodes slide past
//      each other, their cells change although the ice neither opens nor closes;
//      the exchange keeps concentration and thickness as they were. Stress and damage
//      stay with their node: the exchange would blur narrow fractures
//   5. every `every` steps, or sooner if nodes move fast: renoding
//   6. nodes with less than 5 % ice (WATER in mesh/renode.js) become open water, and
//      their neighbours get the ice
//   7. ice that no longer fits into its cell (a > A): next to the open boundary it
//      leaves the domain; elsewhere it ridges: a = A with the same volume, so the
//      ice gets thicker (`ridged` counts the area that is lost in this way)

import { cellOperator, cellStrainRate, cellSizes, which } from '../numerics/cells.js';
import { coriolis, fillOpenWater, solveVelocity, PHYSICS, MIN_SLAB } from '../physics/momentum.js';
import { CLOSED, OPEN } from '../mesh/generate.js';
import { createOutline } from '../mesh/outline.js';
import { triangulate, shares, cellPolygons } from '../mesh/voronoi.js';
import { changeNodes } from '../mesh/flips.js';
import { exchange } from '../mesh/exchange.js';
import { renode, mix, WATER } from '../mesh/renode.js';
import { REMESH_DEFAULTS } from '../mesh/remesh.js';
import { runSubsteps } from './nodalsteps.js';
import { createStore } from './pool.js';
import { RHEOLOGIES } from '../rheology/index.js';

const OPEN_WATER_PASSES = 50, MAX_SUBSTEPS = 5000;     // as in the element scheme (model.js)
// Threads are used only when a step has at least this much work (cells × sub-steps): below
// it, starting the threads costs more than it saves
const PARALLEL_WORK = 5e4;
const PASSES = 4;                                     // renoding: repeated at most so many times
const FAR = 0.2;                                      // renoding: due when nodes may have moved this far, × h
const NODE = ['x', 'y', 'u', 'v', 'us', 'vs', 'a', 'V'];   // what is stored per node, besides rstate

// mesh, ice: as for createModel (model.js); ice is per triangle of `mesh`. `inside`
// is not needed here: the outline comes from the edges of the mesh.
// opts: h (resolution, m), params (of the rheology), maxPile (m), damping, remeshOn,
//   remesh: { minEdge, maxEdge, every }
//   flow   (x, y, t) -> [u, v]: a given velocity of the ice instead of the
//          momentum equation, for tests
export function createNodalModel(mesh, ice, inside, rheology, opts = {}) {
  const h = opts.h ?? mesh.h ?? 50e3;                 // mesh resolution, m
  const outline = createOutline(mesh, h), { no } = outline;
  const { a, V } = nodalIce(mesh, ice, outline), zeros = () => new Float64Array(a.length);
  const s = {
    x: Float64Array.from(outline.order, i => mesh.x[i]), y: Float64Array.from(outline.order, i => mesh.y[i]),
    u: zeros(), v: zeros(), us: zeros(), vs: zeros(), a, V,
    rheology, rstate: rheology.createState(a.length, opts.params ?? {}),
    time: 0,
    exported: { area: 0, volume: 0 },
    ridged: 0,                                        // ice area lost to ridging, m²
    renoding: { passes: 0, inserted: 0, removed: 0 },
  };
  connect();
  fit();
  const res = Math.sqrt(outline.area / (mesh.tri.length / 3));   // as in the element scheme
  let maxPile = opts.maxPile ?? 20;                   // m
  let damping = opts.damping ?? 0.3;                  // strength of the damping of zigzag motion, α in cells.js
  let remeshOn = opts.remeshOn ?? true, remeshOpts = { ...REMESH_DEFAULTS, ...opts.remesh };
  let quiet = 0, path = 0;                            // steps until the next renoding, m moved since the last
  let work = null;                                    // arrays for the momentum equation
  let substeps = 1;                                   // sub-steps used in the last step
  let pool = null, threads = 1;                       // thread pool (pool.js), threads used in the last step
  let store = createStore();                          // memory for the sub-steps (pool.js)
  const scratch = {};                                 // the rheology's scratch memory (prepare)

  function step(dt, forcing, params) {
    velocities(dt, forcing, params);

    // 2. move
    const old = s.mesh;
    const left = new Uint8Array(s.x.length);          // nodes that leave through the open boundary
    let ox = s.x.slice(), oy = s.y.slice(), leaving = false, fastest = 0;
    for (let i = no; i < left.length; i++) {
      if (meets(i, dt) === OPEN) {
        left[i] = 1; leaving = true;
        s.exported.area += s.a[i]; s.exported.volume += s.V[i];
      }
      s.x[i] += s.u[i] * dt; s.y[i] += s.v[i] * dt;
      fastest = Math.max(fastest, Math.hypot(s.u[i], s.v[i]));
    }
    path += fastest * dt;
    let n = 0, from = old;
    const number = Int32Array.from(left, gone => (gone ? -1 : n++));   // new number of each old node
    if (leaving) {
      from = changeNodes(old, ox, oy, number);
      const stay = arr => arr.filter((_, i) => !left[i]);
      for (const k of NODE) s[k] = stay(s[k]);
      for (const k of Object.keys(s.rstate)) s.rstate[k] = stay(s.rstate[k]);
      ox = stay(ox); oy = stay(oy);
    }

    // 3. triangulation at the new places
    connect(from);
    if (s.rheology.pileGuard) limitPile(ox, oy);

    // 4. exchange of ice between neighbouring cells
    exchange(s, old, number, outline);

    // 5. renoding
    if (remeshOn && (--quiet < 0 || path > FAR * h)) {
      quiet = remeshOpts.every - 1; path = 0;
      for (let pass = 0; pass < PASSES; pass++) {
        const r = renode(s, s.mesh, outline, remeshOpts);
        if (!r) break;
        for (const k of [...NODE, 'rstate', 'mesh']) s[k] = r[k];
        s.renoding.passes++; s.renoding.inserted += r.inserted; s.renoding.removed += r.removed;
      }
    }

    clearThin();
    fit();
    s.time += dt;
  }

  // 1. velocities of all nodes
  function velocities(dt, forcing, params) {
    const { x, y, u, v, us, vs, a, V } = s, n = x.length;
    if (work?.mass.length !== n) {
      const F = () => new Float64Array(n);
      work = { mass: F(), cor: F(), zero: F(), tmp: new Float64Array(2 * n), fixed: new Uint8Array(n) };
      for (let i = 0; i < no; i++) work.fixed[i] = outline.type[i] === CLOSED ? 1 : 0;
    }
    const { mass, cor, zero, tmp, fixed } = work;
    for (let i = 0; i < n; i++) {
      mass[i] = a[i] > 0 ? PHYSICS.rhoIce * V[i] / a[i] : 0;
      if (mass[i] === 0) u[i] = v[i] = us[i] = vs[i] = 0;   // open water: filled in below
    }
    if (!opts.flow) coriolis(x, y, cor);
    else for (let i = no; i < n; i++) if (mass[i] > 0) [us[i], vs[i]] = opts.flow(x[i], y[i], s.time);
    let ice = null;                                   // the cells with ice, if there is stress
    if (s.rheology.noStress) {
      // drag of the new velocity: nodes that the coast stops start from rest every step
      if (!opts.flow) solveVelocity({ u: us, v: vs, mass, cor, fixed, rarea: zero, fx: zero, fy: zero, newDrag: true }, forcing, dt);
      u.set(us); v.set(vs); substeps = threads = 1;
    } else ice = withStress(dt, forcing, params, mass, cor);
    // ice stops at the coast before its velocity spreads into the open water
    for (let i = no; i < n; i++) if (mass[i] > 0) meets(i, dt);
    if (ice) scaleStress(ice, dt);
    // nodes on the open boundary get a velocity too, although they do not move
    fillOpenWater(u, v, mass, fixed, s.mesh.nb, OPEN_WATER_PASSES, tmp);
    for (let i = 0; i < n; i++) if (mass[i] === 0) { us[i] = u[i]; vs[i] = v[i]; }
  }

  // 1. sub-steps with stress (nodalsteps.js): new stress and damage, the velocities us, vs and their
  // mean u, v of the nodes with ice. The sub-steps work on copies, for these nodes only, one after the
  // other: their arrays are shorter, and threads can share them. Returns the numbers of these nodes,
  // `cells`, and the strain rate and force of their cells as sums over neighbours, `op` (cells.js)
  function withStress(dt, forcing, params, mass, cor) {
    const { x, y, u, v, us, vs, mesh, rstate, rheology: rh } = s, cells = which(x.length, i => mass[i] > 0), m = cells.length;
    // the helpers find the rheology by its id
    const canShare = !!pool && !pool.broken && RHEOLOGIES.find(r => r.id === rh.id) === rh;
    store.clear(canShare);
    const F = (n = m) => store.take(Float64Array, n);
    const pick = a => { const to = F(); for (let k = 0; k < m; k++) to[k] = a[cells[k]]; return to; };
    const { size, alt } = cellSizes(x, y, mesh), state = Object.fromEntries(Object.entries(rstate).map(([name, a]) => [name, pick(a)]));
    const rarea = F(), hm = F(), stiff = F();
    // slab thickness of the lightest node that the stress of a cell moves: the limit for the
    // sub-steps of the rheology depends on it (see model.js)
    const slab = i => Math.max(MIN_SLAB, mass[i] / PHYSICS.rhoIce), { start, list } = mesh.nb;
    for (let k = 0; k < m; k++) {
      const i = cells[k];
      rarea[k] = 1 / mesh.area[i]; hm[k] = slab(i);
      for (let q = start[i]; q < start[i + 1]; q++) if (mass[list[q]] > 0) hm[k] = Math.min(hm[k], slab(list[q]));
    }
    const job = {
      nodal: true, K: 1, params, forcing, dt, dx: h, res, rheologyId: rh.id, given: !!opts.flow,
      c: pick(s.c), h: pick(s.h), area: pick(mesh.area), size: pick(size), state,
      us: pick(us), vs: pick(vs), u: F(), v: F(), sum: F(4 * m),
      mass: pick(mass), rarea, cor: pick(cor), fixed: store.take(Uint8Array, m),
      exx: F(), eyy: F(), exy: F(), sxx: F(), syy: F(), sxy: F(),
    };
    const ctx = { ...job, ne: m, p: params, work: scratch, hm, alt: pick(alt) };
    substeps = job.nsub = rh.substeps ? Math.min(MAX_SUBSTEPS, Math.max(1, Math.ceil(rh.substeps(ctx)))) : 1;
    if (damping > 0 && rh.stiffness) {
      if (rh.prepare) rh.prepare(ctx);
      rh.stiffness(ctx, stiff);
      // the displacement is the sum of the velocities so far, times the sub-step
      for (let k = 0; k < m; k++) stiff[k] *= damping * (dt / substeps);
    }
    const op = job.op = operator(job.h, stiff, cells, store.take);
    threads = canShare && m * substeps >= PARALLEL_WORK ? pool.K : 1;
    try {
      if (threads > 1) pool.run(job, rh, scratch); else runSubsteps(job, 0, rh, scratch);
    } catch (err) {
      store = createStore();                          // a helper may still write into the old one
      throw err;
    }
    for (let k = 0; k < m; k++) {
      const i = cells[k];
      us[i] = job.us[k]; vs[i] = job.vs[k];
      u[i] = (job.u[k] + us[i]) / substeps; v[i] = (job.v[k] + vs[i]) / substeps;
    }
    for (const name of Object.keys(rstate)) for (let k = 0; k < m; k++) rstate[name][cells[k]] = state[name][k];
    return { cells, op };
  }

  // Strain rate and force as sums over neighbours, with the nodes where they are now: see
  // cellOperator in cells.js, also for the arguments. Without them: all cells, no damping
  function operator(thick = s.h, stiff, cells, make) {
    const { x, y, a, mesh } = s, water = new Uint8Array(x.length);
    for (let i = 0; i < water.length; i++) if (i < no ? outline.type[i] === OPEN : !(a[i] > 0)) water[i] = 1;
    return cellOperator(x, y, mesh, no, water, thick, stiff, cells, make);
  }

  // 1. where the ice opens or closes in this step, the stress scales with the old / the new area,
  // as c and h do (as in the neXtSIM code)
  function scaleStress({ cells, op }, dt) {
    const { u, v, rstate: { sxx, syy, sxy } } = s, m = cells.length;
    if (!sxx || !syy || !sxy) return;
    const [U, V, exx, eyy, exy] = Array.from({ length: 5 }, () => store.take(Float64Array, m));
    for (let k = 0; k < m; k++) { U[k] = u[cells[k]]; V[k] = v[cells[k]]; }
    cellStrainRate(op, U, V, exx, eyy, exy);
    for (let k = 0; k < m; k++) {
      const i = cells[k], r = 1 / Math.max(0.5, 1 + dt * (exx[k] + eyy[k]));
      sxx[i] *= r; syy[i] *= r; sxy[i] *= r;
    }
  }

  // What does node i meet in this step (see outline.js)? The coast stops it.
  function meets(i, dt) {
    const { x, y, u, v } = s, met = outline.meets(x[i], y[i], x[i] + u[i] * dt, y[i] + v[i] * dt);
    if (met === CLOSED) u[i] = v[i] = s.us[i] = s.vs[i] = 0;
    return met;
  }

  // 3. triangulation and cells, starting from the triangulation `from` of the same nodes
  // at other places. Of two nodes at the same place one gets no cell, and its ice
  // would be lost: move it aside
  function connect(from = s.mesh) {
    for (let round = 0; round < 10; round++) {
      s.mesh = triangulate(s.x, s.y, outline, round ? null : from);
      let alone = 0;
      for (let i = no; i < s.x.length; i++) if (!(s.mesh.area[i] > 0)) s.x[i] += 0.01 * h * ++alone;
      if (!alone) return;
    }
  }

  // 3. put nodes back that would pile ice up beyond maxPile
  function limitPile(ox, oy) {
    for (let round = 0; round < 20; round++) {
      const { x, y, u, v, a, V, mesh: { area, openNb, nb } } = s;
      let moved = 0;
      const back = i => {
        if (i < no || (x[i] === ox[i] && y[i] === oy[i])) return;
        x[i] = ox[i]; y[i] = oy[i]; u[i] = v[i] = s.us[i] = s.vs[i] = 0; moved++;
      };
      for (let i = no; i < x.length; i++) {
        if (!(a[i] > area[i]) || openNb[i] || V[i] / area[i] <= maxPile) continue;
        back(i);
        for (let q = nb.start[i]; q < nb.start[i + 1]; q++) back(nb.list[q]);
      }
      if (!moved) return;
      connect();
    }
  }

  // 6. nodes with little ice become open water: neighbours that hold enough get the
  // ice, in equal parts. If there are none, the node keeps it, so that no ice is lost
  function clearThin() {
    const { a, V, mesh: { area, nb } } = s, enough = i => i >= no && a[i] >= WATER * area[i];
    for (let i = no; i < a.length; i++) {
      if (!(a[i] > 0) || enough(i)) continue;
      const to = nb.list.subarray(nb.start[i], nb.start[i + 1]).filter(enough);
      if (!to.length) continue;
      for (const j of to) {
        mix(s.rstate, j, a[j], s.rstate, i, a[i] / to.length);
        a[j] += a[i] / to.length; V[j] += V[i] / to.length;
      }
      a[i] = V[i] = 0;
      for (const arr of Object.values(s.rstate)) arr[i] = 0;
    }
  }

  // 7. ice that no longer fits into its cell; concentration and thickness
  function fit() {
    const { a, V, mesh: { area, openNb } } = s, n = a.length;
    s.c = new Float64Array(n); s.h = new Float64Array(n);
    for (let i = no; i < n; i++) {
      if (!(a[i] > 0)) continue;
      const over = a[i] - area[i];
      if (over > 0) {
        if (openNb[i]) {
          const f = over / a[i];
          s.exported.area += over; s.exported.volume += f * V[i];
          V[i] *= 1 - f;
        } else s.ridged += over;
        a[i] = area[i];
      }
      s.c[i] = a[i] / area[i]; s.h[i] = V[i] / area[i];
    }
    s.tri = s.mesh.tri;
  }

  // settings that can change while the model runs (as in model.js)
  function setOptions(o) {
    if (o.maxPile !== undefined) maxPile = o.maxPile;
    if (o.damping !== undefined) damping = o.damping;
    if (o.remeshOn !== undefined) remeshOn = o.remeshOn;
    if (o.remesh) { remeshOpts = { ...REMESH_DEFAULTS, ...o.remesh }; quiet = 0; }
  }

  function setRheology(r, params) {
    s.rheology = r;
    s.rstate = r.createState(s.x.length, params);
  }
  // Use a thread pool (pool.js) for the sub-steps, or none (null)
  function setPool(p) { pool = p; }

  // For display: the polygons of the cells (see cellPolygons), and per node, like c and h,
  // the fields of the element scheme (see model.js): div, shear, sN, tau, and damage d if the
  // rheology has it. The strain rate comes from the motion in the last step
  function fields() {
    const { start, px, py, side } = cellPolygons(s.x, s.y, s.mesh, outline), F = () => new Float64Array(s.x.length);
    const exx = F(), eyy = F(), exy = F(), { sxx = F(), syy = F(), sxy = F(), d } = s.rstate;
    const shear = (xx, yy, xy) => Math.sqrt((xx - yy) ** 2 + 4 * xy ** 2);
    cellStrainRate(operator(), s.u, s.v, exx, eyy, exy);
    return {
      cellStart: start, cellX: px, cellY: py, cellSide: side,
      div: Float32Array.from(exx, (xx, i) => xx + eyy[i]),
      shear: Float32Array.from(exx, (xx, i) => shear(xx, eyy[i], exy[i])),
      sN: Float32Array.from(sxx, (xx, i) => 0.5 * (xx + syy[i])),
      tau: Float32Array.from(sxx, (xx, i) => 0.5 * shear(xx, syy[i], sxy[i])),
      ...(d && { d: Float32Array.from(d) }),
    };
  }

  function stats() {
    const { a, V, u, v } = s, n = a.length;
    let area = 0, volume = 0, hmax = 0, vmax = 0, vsum = 0;
    for (let i = 0; i < n; i++) {
      area += a[i]; volume += V[i]; hmax = Math.max(hmax, s.h[i]);
      const sp = Math.hypot(u[i], v[i]); vmax = Math.max(vmax, sp); vsum += sp;
    }
    return {
      time: s.time, area, volume, hmax, vmax, vmean: vsum / n, exported: s.exported, ridged: s.ridged,
      nodes: n, triangles: s.tri.length / 3, res, substeps, threads, renoding: { ...s.renoding },
    };
  }

  return { state: s, outline, step, stats, fields, setRheology, setOptions, setPool };
}

// Ice of each node's cell from the ice of the triangles of `mesh`: ice area and
// volume are summed over the shares of the triangles in the cell (voronoi.js). The
// ice in the cells of outline nodes is left out, and so is ice below the limit WATER.
function nodalIce(mesh, ice, { order, no, edge }) {
  const { x, y, tri } = mesh, n = order.length, number = new Int32Array(n);
  order.forEach((old, i) => { number[old] = i; });
  const a = new Float64Array(n), V = new Float64Array(n), A = new Float64Array(n), w = new Float64Array(3);
  const isOutline = (p, q) => edge(number[p], number[q]) >= 0;
  for (let e = 0; e < tri.length / 3; e++) {
    const v = tri.subarray(3 * e, 3 * e + 3);
    shares(x, y, v[0], v[1], v[2], isOutline(v[1], v[2]), isOutline(v[2], v[0]), isOutline(v[0], v[1]), w);
    for (let k = 0; k < 3; k++) {
      const i = number[v[k]];
      A[i] += w[k]; a[i] += w[k] * ice.c[e]; V[i] += w[k] * ice.h[e];
    }
  }
  for (let i = 0; i < n; i++) {
    const c = a[i] / A[i];
    if (i < no || !(c >= WATER) || !(V[i] > 0)) a[i] = V[i] = 0;
    else if (c > 1) { a[i] /= c; V[i] /= c; }         // shares can be negative: overshoot at an ice edge
  }
  return { a, V };
}
