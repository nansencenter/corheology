// Renoding: adds nodes where they have become sparse and removes them where
// they crowd. It is the nodal scheme's counterpart of remeshing (remesh.js).
//
//   remove   one of two interior nodes closer than minEdge × h: the one with less
//            ice. Outline nodes stay; interior nodes keep a distance from them by
//            themselves (outline.js, GAP)
//   insert   a node at the middle of an edge longer than maxEdge × h (not of an
//            outline edge), if no other node is close
//
// Ice moves between cells with the area that changes hands, so ice area and
// volume are conserved to rounding:
//
//   removal            The removed node's ice goes to its neighbours, in
//                      proportion to the area that they gain.
//   insertion in ice   Each neighbour gives the new node the ice of the area
//                      that it loses.
//   insertion where    If an end of the edge is open water (an outline node or a
//   ice recedes        node without ice), the new node is open water too: its
//                      neighbours keep their ice, and give away only what no
//                      longer fits. With the rule for insertion in ice, new
//                      nodes would take ice from the pack, and water that opens
//                      at a coast or behind the pack would never be free of ice.
//
// Outline nodes never get ice. If a removed node's ice does not fit into the
// interior cells around it, their concentration exceeds 1 until the model
// ridges or exports the rest (model/nodal.js).
//
// Stress and damage are properties of the ice, not amounts. They go along with it: the
// node that gets ice has the mean of both, weighted by ice area (mix).

import { REMESH_DEFAULTS } from './remesh.js';
import { triangulate } from './voronoi.js';
import { next, changeNodes } from './flips.js';

// A node with less ice than this (concentration) counts as open water, here, in
// exchange.js and in model/nodal.js.
export const WATER = 0.05;
// Smallest distance of a new node from any other, × h (minEdge if that is more:
// it would be removed again)
const CLEAR = 0.6;

// Ice of the area `da`, with the properties of node j in `from`, joins the ice of node i,
// of the area a, with those in `to`. from, to: { name: one value per node }
export function mix(to, i, a, from, j, da) {
  if (da > 0) for (const k of Object.keys(to)) to[k][i] = (a * to[k][i] + da * from[k][j]) / (a + da);
}

// s: nodes { x, y, u, v, us, vs, a, V, rstate } (a ice area, V ice volume; see
// model/nodal.js), m: their triangulation (voronoi.js), outline: see outline.js.
// Returns null if there is nothing to do, or the new nodes and triangulation
//   { x, y, u, v, us, vs, a, V, rstate, mesh, old, inserted, removed }
// old: the number that each node had before; −1 for a new one
export function renode(s, m, outline, opts = {}) {
  const { minEdge, maxEdge } = { ...REMESH_DEFAULTS, ...opts };
  const { x, y, a, V } = s, { tri, twin, nb, area } = m, { no, h } = outline, n = x.length;
  const each = (i, f) => { for (let q = nb.start[i]; q < nb.start[i + 1]; q++) f(nb.list[q]); };
  const some = (i, f) => { for (let q = nb.start[i]; q < nb.start[i + 1]; q++) if (f(nb.list[q])) return true; return false; };

  // edges that are too short or too long, worst first
  const lmin2 = (minEdge * h) ** 2, lmax2 = (maxEdge * h) ** 2, found = [];
  for (let e = 0; e < tri.length; e++) {
    if (twin[e] < e) continue;                             // each edge once, and none of the outline
    const i = Math.min(tri[e], tri[next(e)]), j = Math.max(tri[e], tri[next(e)]);
    const l2 = (x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2;
    if (l2 < lmin2 && i >= no) found.push({ e, i, j, short: true, bad: lmin2 / l2 });
    else if (l2 > lmax2) found.push({ e, i, j, short: false, bad: l2 / lmax2 });
  }
  found.sort((p, q) => q.bad - p.bad);

  // choose where to change something; `busy` marks the interior nodes whose cells
  // change, so that no cell is changed twice: the rest waits for the next pass. It
  // also marks the ends of an edge that gets a node, so that no triangle has two
  const sites = [], busy = new Uint8Array(n), clear2 = (Math.max(CLEAR, minEdge) * h) ** 2;
  const isBusy = k => busy[k] === 1, mark = k => { if (k >= no) busy[k] = 1; };
  for (const { e, i, j, short } of found) {
    const r = !short ? -1 : a[j] < a[i] ? j : i, around = short ? [r] : [i, j];
    if (around.some(k => isBusy(k) || some(k, isBusy))) continue;
    const X = (x[i] + x[j]) / 2, Y = (y[i] + y[j]) / 2;
    const close = k => (x[k] - X) ** 2 + (y[k] - Y) ** 2 < clear2;
    if (!short && (outline.near(X, Y) || around.some(k => some(k, close)))) continue;
    sites.push({ e, x: X, y: Y, i, j, remove: r });
    for (const k of around) { busy[k] = 1; each(k, mark); }
  }
  if (!sites.length) return null;

  // new list of nodes: the old ones that stay, then the new ones
  const gone = new Uint8Array(n), added = sites.filter(q => q.remove < 0);
  for (const q of sites) if (q.remove >= 0) gone[q.remove] = 1;
  const old = [], number = new Int32Array(n).fill(-1);     // old[new number], number[old number]
  for (let i = 0; i < n; i++) if (!gone[i]) { number[i] = old.length; old.push(i); }
  const kept = old.length, F = f => Float64Array.from({ length: kept + added.length }, f);
  for (const _ of added) old.push(-1);
  const stay = (arr, f) => F((_, i) => (i < kept ? arr[old[i]] : f(added[i - kept])));
  const mean = arr => stay(arr, q => (arr[q.i] + arr[q.j]) / 2);
  const r = { x: mean(x), y: mean(y), u: mean(s.u), v: mean(s.v), us: mean(s.us), vs: mean(s.vs),
    a: stay(a, () => 0), V: stay(V, () => 0),
    rstate: Object.fromEntries(Object.entries(s.rstate).map(([k, arr]) => [k, stay(arr, () => 0)])),
    old, inserted: added.length, removed: sites.length - added.length };
  r.mesh = triangulate(r.x, r.y, outline, changeNodes(m, x, y, number, added.map(q => q.e)));

  // move fraction f of the ice of node i (new number) to node k
  const give = (i, k, f) => {
    mix(r.rstate, k, r.a[k], r.rstate, i, f * r.a[i]);
    r.a[k] += f * r.a[i]; r.V[k] += f * r.V[i];
    r.a[i] *= 1 - f; r.V[i] *= 1 - f;
  };
  const conc = i => (a[i] > 0 ? Math.min(1, a[i] / area[i]) : 0);
  const water = i => conc(i) < WATER;

  added.forEach((q, k) => {
    const p = kept + k, recedes = water(q.i) || water(q.j), { start, list } = r.mesh.nb;
    for (let e = start[p]; e < start[p + 1]; e++) {
      const i = list[e];
      if (i < no || i >= kept || !(r.a[i] > 0)) continue;
      const before = area[old[i]], after = r.mesh.area[i];
      if (recedes) {
        // what no longer fits, if the cell may get as compact as the ice around it
        let c = conc(old[i]);
        each(old[i], j => { c = Math.max(c, conc(j)); });
        give(i, p, Math.max(0, 1 - c * after / r.a[i]));
      } else give(i, p, Math.max(0, 1 - after / before));
    }
  });

  for (const q of sites) {
    if (q.remove < 0 || !(a[q.remove] > 0)) continue;
    const to = [];
    each(q.remove, j => { if (j >= no) to.push(number[j]); });
    const gain = to.map(i => Math.max(0, r.mesh.area[i] - area[old[i]]));
    const total = gain.reduce((p, g) => p + g, 0);
    to.forEach((i, k) => {
      const f = total > 0 ? gain[k] / total : 1 / to.length;
      mix(r.rstate, i, r.a[i], s.rstate, q.remove, f * a[q.remove]);
      r.a[i] += f * a[q.remove]; r.V[i] += f * V[q.remove];
    });
  }
  return r;
}
