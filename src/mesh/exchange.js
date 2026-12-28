// Exchange of ice between neighbouring cells, for the nodal scheme
// (model/nodal.js).
//
// A node keeps its ice when it moves, but its Voronoi cell does not keep its
// area: where nodes slide past each other, cells change their shape and area
// although the ice neither opens nor closes. Concentration and thickness would
// change with them, and compact ice would ridge. So cells hand on the ice of
// the area that changes hands in this way.
//
// Which area is that? Take a triangle of the mesh before the move, and move it
// with its nodes. Its area changes from S to S', and the share of corner P's
// cell in it (voronoi.js) from A_P to A_P'. The ice moves linearly inside the
// triangle: if it only opened or closed, the share would become A_P S'/S, the
// "expected" share. The rest,
//
//   d_P = A_P' − A_P S'/S
//
// comes from the new shape of the cells. Over the three corners it adds up to
// zero, so they hand area to each other; corner Q gives corner P
//
//   (d_P − d_Q) / 3
//
// The two triangles of an edge are added up, and the net area takes ice with it,
// with the concentration and thickness of the cell that gives it (first order).
//
// Only cells that hold ice take part. Open water, and the strip along the
// outline, neither get ice nor give any: a cell that gains area from them gains
// water, and its ice gets denser when it loses area to them. So the ice edge
// stays sharp, but cells along a coast can still ridge a little.
//
// Not counted: where the triangulation flips an edge, the cells differ a little
// from the sum of these areas. In a linear shear flow, the concentration is then
// off by up to 4e-4 after 30 % shear in steps of 3 %, or 5e-6 in steps of 0.3 %.

import { shares } from './voronoi.js';
import { next } from './flips.js';
import { WATER } from './renode.js';

// No exchange in a triangle whose area changes by more than this factor in one
// step, or that turns over: its nodes moved too far (a storm with long steps).
const FACTOR = 2;
// A cell gives at most this part of its ice in one step.
const MOST = 0.5;

// s       the nodes after the move { x, y, a, V }; ice area a and volume V are
//         changed in place
// old     the triangulation before the move (voronoi.js), with the numbering of
//         that time
// number  the number in s of each node in `old`; −1 if it has left the domain
export function exchange(s, old, number, { no }) {
  const { tri, twin, share, area } = old, { a, V } = s, n = number.length;
  const ice = new Uint8Array(n);                           // cells that take part
  for (let i = no; i < n; i++) {
    const k = number[i];
    if (k >= 0 && a[k] > 0 && a[k] >= WATER * area[i]) ice[i] = 1;
  }

  // per half-edge e: area that tri[e] gains from the next corner of the triangle, m²
  const gain = new Float64Array(tri.length), expected = new Float64Array(n), d = new Float64Array(3);
  for (let e = 0; e < tri.length; e += 3) {
    const i = tri[e], j = tri[e + 1], k = tri[e + 2];
    if (!(ice[i] || ice[j] || ice[k])) continue;
    let f = 0;                                             // S' / S
    if (number[i] >= 0 && number[j] >= 0 && number[k] >= 0)
      f = shares(s.x, s.y, number[i], number[j], number[k], twin[e + 1] < 0, twin[e + 2] < 0, twin[e] < 0, d)
        / (share[e] + share[e + 1] + share[e + 2]);
    if (f > 1 / FACTOR && f < FACTOR) {
      for (let q = 0; q < 3; q++) d[q] -= f * share[e + q];
      for (let q = 0; q < 3; q++) gain[e + q] = (d[q] - d[(q + 1) % 3]) / 3;
    } else f = 1;                                          // no exchange here
    expected[i] += f * share[e]; expected[j] += f * share[e + 1]; expected[k] += f * share[e + 2];
  }

  // net area per edge between two ice cells: from tri[next(e)] to tri[e], or back if negative
  const edges = new Int32Array(tri.length / 2), out = new Float64Array(n);
  let count = 0;
  for (let e = 0; e < tri.length; e++) {
    const i = tri[e], j = tri[next(e)];
    if (twin[e] < e || !ice[i] || !ice[j]) continue;       // each edge once
    const net = gain[e] - gain[twin[e]];
    if (net === 0) continue;
    gain[e] = net; edges[count++] = e;
    out[net > 0 ? j : i] += Math.abs(net);
  }

  // the ice goes along
  const a0 = a.slice(), V0 = V.slice();
  for (let q = 0; q < count; q++) {
    const e = edges[q], net = gain[e], i = tri[e], j = tri[next(e)];
    const from = net > 0 ? j : i, k = number[from], to = number[net > 0 ? i : j];
    const f = Math.abs(net) / Math.max(expected[from], out[from] / MOST);
    a[k] -= f * a0[k]; V[k] -= f * V0[k];
    a[to] += f * a0[k]; V[to] += f * V0[k];
  }
}
