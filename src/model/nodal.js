// Nodal scheme: everything is stored on the nodes. An alternative to the
// element scheme in model.js, with the same interface; so far for free drift only.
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
//   u, v    velocity, m/s
// The strain rate of the cells (numerics/cells.js) is not stored, and free drift does
// not need it: it is computed for the map only.
//
// The domain is fixed (mesh/outline.js). Outline nodes, on the coast and on the
// open boundary, never move and never hold ice; they are numbered first. Their
// cells are a strip of open water along the outline, half a cell wide.
//
// One time step dt:
//   1. velocities from the momentum equation (physics/momentum.js); velocities of
//      nodes without ice are smoothed out from the ice, as in the element scheme
//   2. nodes move. At the coast they stop, at a small distance (outline.js, GAP);
//      at the open boundary they leave the domain with their ice ("exported")
//   3. triangulation and cell areas at the new places. Nothing stops ice squeezing
//      into the coast in free drift, so nodes whose slab thickness would exceed
//      `maxPile` go back to where they were, with their neighbours
//   4. neighbouring cells exchange ice (mesh/exchange.js). Where nodes slide past
//      each other, their cells change although the ice neither opens nor closes;
//      the exchange keeps concentration and thickness as they were
//   5. every `every` steps, or sooner if nodes move fast: renoding
//   6. nodes with less than 5 % ice (WATER in mesh/renode.js) become open water, and
//      their neighbours get the ice
//   7. ice that no longer fits into its cell (a > A): next to the open boundary it
//      leaves the domain; elsewhere it ridges: a = A with the same volume, so the
//      ice gets thicker (`ridged` counts the area that is lost in this way)

import { geometry } from '../numerics/fem.js';
import { cellWeights, cellStrainRate } from '../numerics/cells.js';
import { coriolis, fillOpenWater, solveVelocity, PHYSICS } from '../physics/momentum.js';
import { CLOSED, OPEN } from '../mesh/generate.js';
import { createOutline } from '../mesh/outline.js';
import { triangulate, shares, cellPolygons } from '../mesh/voronoi.js';
import { changeNodes } from '../mesh/flips.js';
import { exchange } from '../mesh/exchange.js';
import { renode, WATER } from '../mesh/renode.js';
import { REMESH_DEFAULTS } from '../mesh/remesh.js';

const OPEN_WATER_PASSES = 50;                         // as in the element scheme (model.js)
const PASSES = 4;                                     // renoding: repeated at most so many times
const FAR = 0.2;                                      // renoding: due when nodes may have moved this far, × h
const NODE = ['x', 'y', 'u', 'v', 'a', 'V'];          // what is stored per node

// mesh, ice: as for createModel (model.js); ice is per triangle of `mesh`. `inside`
// is not needed here: the outline comes from the edges of the mesh.
// opts: h (resolution, m), maxPile (m), remeshOn, remesh: { minEdge, maxEdge, every }
//   flow   (x, y, t) -> [u, v]: a given velocity of the ice instead of the
//          momentum equation, for tests
export function createNodalModel(mesh, ice, inside, rheology, opts = {}) {
  requireFreeDrift(rheology);
  const h = opts.h ?? mesh.h ?? 50e3;                 // mesh resolution, m
  const outline = createOutline(mesh, h), { no } = outline;
  const { a, V } = nodalIce(mesh, ice, outline);
  const s = {
    x: Float64Array.from(outline.order, i => mesh.x[i]), y: Float64Array.from(outline.order, i => mesh.y[i]),
    u: new Float64Array(a.length), v: new Float64Array(a.length), a, V,
    time: 0,
    exported: { area: 0, volume: 0 },
    ridged: 0,                                        // ice area lost to ridging, m²
    renoding: { passes: 0, inserted: 0, removed: 0 },
  };
  connect();
  fit();
  const res = Math.sqrt(outline.area / (mesh.tri.length / 3));   // as in the element scheme
  let maxPile = opts.maxPile ?? 20;                   // m
  let remeshOn = opts.remeshOn ?? true, remeshOpts = { ...REMESH_DEFAULTS, ...opts.remesh };
  let quiet = 0, path = 0;                            // steps until the next renoding, m moved since the last
  let work = null;                                    // arrays for the momentum equation

  function step(dt, forcing) {
    velocities(dt, forcing);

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
      ox = stay(ox); oy = stay(oy);
    }

    // 3. triangulation at the new places
    connect(from);
    limitPile(ox, oy);

    // 4. exchange of ice between neighbouring cells
    exchange(s, old, number, outline);

    // 5. renoding
    if (remeshOn && (--quiet < 0 || path > FAR * h)) {
      quiet = remeshOpts.every - 1; path = 0;
      for (let pass = 0; pass < PASSES; pass++) {
        const r = renode(s, s.mesh, outline, remeshOpts);
        if (!r) break;
        for (const k of [...NODE, 'mesh']) s[k] = r[k];
        s.renoding.passes++; s.renoding.inserted += r.inserted; s.renoding.removed += r.removed;
      }
    }

    clearThin();
    fit();
    s.time += dt;
  }

  // 1. velocities of all nodes
  function velocities(dt, forcing) {
    const { x, y, u, v, a, V } = s, n = x.length;
    if (work?.mass.length !== n) {
      const F = () => new Float64Array(n);
      work = { mass: F(), cor: F(), zero: F(), tmp: new Float64Array(2 * n), fixed: new Uint8Array(n) };
      for (let i = 0; i < no; i++) work.fixed[i] = outline.type[i] === CLOSED ? 1 : 0;
    }
    const { mass, cor, zero, tmp, fixed } = work;
    for (let i = 0; i < n; i++) {
      mass[i] = a[i] > 0 ? PHYSICS.rhoIce * V[i] / a[i] : 0;
      if (mass[i] === 0) u[i] = v[i] = 0;             // open water: filled in below
    }
    if (opts.flow) {
      for (let i = no; i < n; i++) if (mass[i] > 0) [u[i], v[i]] = opts.flow(x[i], y[i], s.time);
    } else {
      coriolis(x, y, cor);
      // drag of the new velocity: nodes that the coast stops start from rest every step
      solveVelocity({ u, v, mass, rarea: zero, fx: zero, fy: zero, cor, fixed, newDrag: true }, forcing, dt);
    }
    // ice stops at the coast before its velocity spreads into the open water
    for (let i = no; i < n; i++) if (mass[i] > 0) meets(i, dt);
    // nodes on the open boundary get a velocity too, although they do not move
    fillOpenWater(u, v, mass, fixed, s.mesh.nb, OPEN_WATER_PASSES, tmp);
  }

  // What does node i meet in this step (see outline.js)? The coast stops it.
  function meets(i, dt) {
    const { x, y, u, v } = s, met = outline.meets(x[i], y[i], x[i] + u[i] * dt, y[i] + v[i] * dt);
    if (met === CLOSED) u[i] = v[i] = 0;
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
        x[i] = ox[i]; y[i] = oy[i]; u[i] = v[i] = 0; moved++;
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
      for (const j of to) { a[j] += a[i] / to.length; V[j] += V[i] / to.length; }
      a[i] = V[i] = 0;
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
    if (o.remeshOn !== undefined) remeshOn = o.remeshOn;
    if (o.remesh) { remeshOpts = { ...REMESH_DEFAULTS, ...o.remesh }; quiet = 0; }
  }

  function setRheology(r) { requireFreeDrift(r); }
  function setPool() {}                               // one thread is enough without sub-steps

  // Strain rate { exx, eyy, exy } of the cells, 1/s, from the motion in the last step
  function strainRate() {
    const { x, y, u, v, a, mesh } = s, { tri } = mesh, n = x.length, ne = tri.length / 3, F = k => new Float64Array(k);
    const g = { area: F(ne), nx: F(3 * ne), ny: F(3 * ne) }, e = { exx: F(n), eyy: F(n), exy: F(n) };
    const water = Uint8Array.from(a, (ice, i) => (i < no ? outline.type[i] === OPEN : !(ice > 0)));
    geometry(x, y, tri, g);
    cellStrainRate(u, v, tri, cellWeights(mesh, no, water), g, { exx: F(ne), eyy: F(ne), exy: F(ne) }, e.exx, e.eyy, e.exy);
    return e;
  }

  // For display: the polygons of the cells (see cellPolygons), and per node, like c
  // and h, the divergence `div` and the maximum shear strain rate `shear` (see model.js)
  function fields() {
    const { start, px, py, side } = cellPolygons(s.x, s.y, s.mesh, outline), { exx, eyy, exy } = strainRate();
    return {
      cellStart: start, cellX: px, cellY: py, cellSide: side,
      div: Float32Array.from(exx, (xx, i) => xx + eyy[i]),
      shear: Float32Array.from(exx, (xx, i) => Math.sqrt((xx - eyy[i]) ** 2 + 4 * exy[i] ** 2)),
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
      nodes: n, triangles: s.tri.length / 3, res, substeps: 1, threads: 1, renoding: { ...s.renoding },
    };
  }

  return { state: s, outline, step, stats, fields, setRheology, setOptions, setPool };
}

function requireFreeDrift(rheology) {
  if (rheology.id !== 'freedrift') throw new Error('the nodal scheme works with free drift only, so far');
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
