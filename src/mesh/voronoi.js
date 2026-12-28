// Voronoi cells of the nodes inside a fixed outline, for the nodal scheme
// (model/nodal.js).
//
// The nodes are joined by a Delaunay triangulation. It is only a helper: it tells
// which nodes are neighbours, and gives the area of each node's Voronoi cell, the
// part of the domain closer to this node than to any other. Nothing is stored on
// triangles. From step to step only the few edges that need it are changed
// (flips.js).
//
// Cell areas. A triangle P, Q, R gives corner P the share
//
//   A_P = (|PR|² cot Q + |PQ|² cot R) / 8
//
// and likewise Q and R; together the shares are the triangle's area. For an
// obtuse triangle some shares are negative. They must stay so: the sum over the
// triangles around a node is then its Voronoi area, which does not jump when
// the triangulation flips an edge between moving nodes.
//
// If an obtuse angle R faces an edge PQ of the outline, the cells reach beyond
// the domain. They are cut off at the outline, which gives
//
//   A_P = |PR|² tan P / 8,   A_Q = |QR|² tan Q / 8,   A_R = area − A_P − A_Q
//
// Outline. A Delaunay triangulation does not know the coast: it can join nodes
// across narrow land and leave out a piece of coast. Missing outline edges are
// put back by flipping the edges that cross them (Sloan, 1993, Adv. Eng.
// Softw. 17, 29–42). The triangles inside the domain are kept, and their edges
// flipped until they are Delaunay again (a constrained Delaunay triangulation).

import Delaunator from '../vendor/delaunator.js';
import { orient2d } from '../vendor/orient2d.js';
import { OPEN } from './generate.js';
import { next, prev, flip, makeDelaunay, moveNodes } from './flips.js';

// Triangulate the nodes (x, y), outline nodes first (see outline.js). `old`: a
// triangulation of the same nodes, at other places, to start from. Without it, or
// if the nodes have moved too far, everything is made anew. Returns
//   tri, twin   the triangles inside the domain, as half-edges (see flips.js): tri
//               has the node numbers, 3 per triangle, counter-clockwise
//   nb       neighbours of each node: list[q] for start[i] ≤ q < start[i + 1]
//   area     area of each node's cell, m²
//   openNb   per node: 1 if a neighbour is on the open boundary
//   total    sum of the triangles' areas, m²
//   share    per half-edge e: the share of node tri[e]'s cell in the triangle, m²
//   kept     true if it was made from `old`, false if anew
export function triangulate(x, y, outline, old = null) {
  const moved = old && moveNodes(old, x, y), { tri, twin } = moved ?? newTriangles(x, y, outline);
  const n = x.length, area = new Float64Array(n), openNb = new Uint8Array(n);
  const share = new Float64Array(tri.length), w = new Float64Array(3);
  const isOpen = i => i < outline.no && outline.type[i] === OPEN;
  let total = 0;
  for (let e = 0; e < tri.length; e += 3) {
    const a = tri[e], b = tri[e + 1], c = tri[e + 2];
    total += shares(x, y, a, b, c, twin[e + 1] < 0, twin[e + 2] < 0, twin[e] < 0, w);
    share[e] = w[0]; share[e + 1] = w[1]; share[e + 2] = w[2];
    area[a] += w[0]; area[b] += w[1]; area[c] += w[2];
    if (isOpen(a) || isOpen(b) || isOpen(c)) openNb[a] = openNb[b] = openNb[c] = 1;
  }
  return { tri, twin, nb: neighbours(tri, twin, n), area, openNb, total, share, kept: !!moved };
}

// A new triangulation { tri, twin } of the domain
function newTriangles(x, y, outline) {
  const n = x.length, xy = new Float64Array(2 * n);
  // y mirrored: Delaunator's triangles are then counter-clockwise on the map
  for (let i = 0; i < n; i++) { xy[2 * i] = x[i]; xy[2 * i + 1] = -y[i]; }
  const { triangles: T, halfedges: H } = new Delaunator(xy);
  restoreOutline(T, H, x, y, outline);

  // the triangles inside the domain only, with new numbers
  const inside = insideDomain(T, H, outline), number = new Int32Array(inside.length);
  let count = 0;
  for (let t = 0; t < inside.length; t++) number[t] = inside[t] ? count++ : -1;
  const tri = new Uint32Array(3 * count), twin = new Int32Array(3 * count);
  for (let e = 0, k = 0; e < T.length; e++) {
    if (number[(e / 3) | 0] < 0) continue;
    const t = H[e] < 0 ? -1 : number[(H[e] / 3) | 0];
    tri[k] = T[e]; twin[k++] = t < 0 ? -1 : 3 * t + H[e] % 3;
  }
  makeDelaunay(x, y, tri, twin);
  return { tri, twin };
}

// Neighbours { start, list } of each of the n nodes (see triangulate)
function neighbours(tri, twin, n) {
  const start = new Int32Array(n + 1);
  // half-edge a → b makes b a neighbour of a; on the outline there is none back
  for (let e = 0; e < tri.length; e++) { start[tri[e] + 1]++; if (twin[e] < 0) start[tri[next(e)] + 1]++; }
  for (let i = 0; i < n; i++) start[i + 1] += start[i];
  const list = new Int32Array(start[n]), fill = start.slice(0, n);
  for (let e = 0; e < tri.length; e++) {
    const a = tri[e], b = tri[next(e)];
    list[fill[a]++] = b;
    if (twin[e] < 0) list[fill[b]++] = a;
  }
  return { start, list };
}

// Shares of the cells of nodes a, b, c in their (counter-clockwise) triangle, m²,
// into w (see the top of this file); returns the triangle's area. outA: is edge
// b c, which faces a, on the outline? Likewise outB (edge c a) and outC (edge a b).
export function shares(x, y, a, b, c, outA, outB, outC, w) {
  const abx = x[b] - x[a], aby = y[b] - y[a], acx = x[c] - x[a], acy = y[c] - y[a];
  const bcx = x[c] - x[b], bcy = y[c] - y[b];
  const S2 = abx * acy - acx * aby;                        // 2 × area
  // scalar product of the two edges at each corner: cot = product / S2
  const da = abx * acx + aby * acy, db = -(abx * bcx + aby * bcy), dc = acx * bcx + acy * bcy;
  const ab = da + db, bc = db + dc, ca = dc + da;          // squared edge lengths
  if (da < 0 && outA) {                                    // cells cut off at the outline
    w[1] = ab * S2 / (8 * db); w[2] = ca * S2 / (8 * dc); w[0] = S2 / 2 - w[1] - w[2];
  } else if (db < 0 && outB) {
    w[2] = bc * S2 / (8 * dc); w[0] = ab * S2 / (8 * da); w[1] = S2 / 2 - w[2] - w[0];
  } else if (dc < 0 && outC) {
    w[0] = ca * S2 / (8 * da); w[1] = bc * S2 / (8 * db); w[2] = S2 / 2 - w[0] - w[1];
  } else {
    // |edge|² cot(angle that faces it) / 8: what the edge gives to each of its ends
    const q = 1 / (8 * S2), wa = bc * da * q, wb = ca * db * q, wc = ab * dc * q;
    w[0] = wb + wc; w[1] = wc + wa; w[2] = wa + wb;
  }
  return S2 / 2;
}

// Polygons of the cells of the interior nodes, for drawing: the corners of cell
// i are (px[k], py[k]), start[i] ≤ k < start[i + 1], counter-clockwise. They are
// the circumcentres of the triangles around the node, cut off at the outline.
// Outline nodes get no polygon (their cells are open water). To draw every line
// once, side[k] is 1 if cell i draws the side from corner k to the next one, 0 if
// the neighbour draws it (or if it lies on the outline).
export function cellPolygons(x, y, { tri, twin }, { no, from }) {
  const n = x.length, start = new Int32Array(n + 1);
  const most = tri.length + from.length;                   // corners: one per triangle and node, or two
  const px = new Float32Array(most), py = new Float32Array(most), side = new Uint8Array(most);
  const at = new Int32Array(n).fill(-1);                   // a half-edge that starts at each node
  for (let e = 0; e < tri.length; e++) at[tri[e]] = e;
  let k = 0;
  for (let i = 0; i < n; i++) {
    start[i] = k;
    if (i < no || at[i] < 0) continue;
    let e = at[i];
    do {                                                   // triangles i, a, b around the node
      const a = tri[next(e)], b = tri[prev(e)];
      const ax = x[a] - x[i], ay = y[a] - y[i], bx = x[b] - x[i], by = y[b] - y[i];
      const a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, d = ax * bx + ay * by;
      if (d < 0 && twin[next(e)] < 0) {
        // points of outline edge a b as far from a (from b) as from the node
        const ta = a2 / (2 * (a2 - d)), tb = b2 / (2 * (b2 - d));
        px[k] = x[a] + ta * (bx - ax); py[k++] = y[a] + ta * (by - ay);
        px[k] = x[b] + tb * (ax - bx); py[k++] = y[b] + tb * (ay - by);
      } else {
        const q = 1 / (2 * (ax * by - ay * bx));
        px[k] = x[i] + (by * a2 - ay * b2) * q; py[k++] = y[i] + (ax * b2 - bx * a2) * q;
      }
      side[k - 1] = b < no || b > i ? 1 : 0;               // shared with cell b
      e = twin[prev(e)];
    } while (e !== at[i] && e >= 0);
  }
  start[n] = k;
  return { start, px: px.slice(0, k), py: py.slice(0, k), side: side.slice(0, k) };
}

// Which triangles are inside the domain (1) or not (0)? No edge crosses the
// outline, so one with an interior node is inside. One with outline nodes only
// is on the left (inside) or right of an outline edge, or has the same answer
// as its neighbours. Beyond the hull of all nodes is outside.
function insideDomain(T, H, { no, edge }) {
  const inside = new Uint8Array(T.length / 3), open = [];  // open: not known yet
  for (let t = 0; t < inside.length; t++) {
    const a = T[3 * t], b = T[3 * t + 1], c = T[3 * t + 2];
    if (a >= no || b >= no || c >= no || edge(a, b) >= 0 || edge(b, c) >= 0 || edge(c, a) >= 0) inside[t] = 1;
    else if (edge(b, a) < 0 && edge(c, b) < 0 && edge(a, c) < 0) { inside[t] = 2; open.push(t); }
  }
  for (let left = open; left.length;) {
    const rest = left.filter(t => {
      for (let e = 3 * t; e < 3 * t + 3; e++) {
        const known = H[e] < 0 ? 0 : inside[(H[e] / 3) | 0];
        if (known < 2) { inside[t] = known; return false; }
      }
      return true;
    });
    if (rest.length === left.length) break;
    left = rest;
  }
  return inside;
}

// Put missing outline edges back into Delaunator's triangulation T, H (in place).
// The edges around them are then not all Delaunay.
function restoreOutline(T, H, x, y, outline) {
  const { no, from, to } = outline, found = new Uint8Array(from.length);
  for (let e = 0; e < T.length; e++) {
    if (T[e] >= no) continue;
    const k = outline.edge(T[e], T[next(e)]);
    if (k >= 0) found[k] = 1;
  }
  for (let k = 0; k < from.length; k++) if (!found[k]) insertEdge(from[k], to[k]);

  // do the segments p q and u v cross (not just touch)?
  function cross(p, q, u, v) {
    const s = (a, b, c) => orient2d(x[a], y[a], x[b], y[b], x[c], y[c]);
    return s(p, q, u) * s(p, q, v) < 0 && s(u, v, p) * s(u, v, q) < 0;
  }

  function insertEdge(p, q) {
    for (let guard = 0; guard < 1e3; guard++) {
      // the edges that cross p q, in order from p
      const crossing = [];
      let e = -1;
      for (let k = 0; k < T.length && e < 0; k++)
        if (T[k] === p && cross(p, q, T[next(k)], T[prev(k)])) e = next(k);
      while (e >= 0) {
        crossing.push(e);
        const o = H[e], w = T[prev(o)];
        if (w === q) break;
        e = cross(p, q, T[next(o)], w) ? next(o) : cross(p, q, w, T[o]) ? prev(o) : -1;
      }
      // flip one whose two triangles form a convex quadrilateral, so that the
      // new edge no longer crosses p q; there always is one (Hanke et al., 1996)
      const f = crossing.find(e => {
        const c = T[prev(e)], d = T[prev(H[e])];
        return cross(c, d, T[e], T[next(e)]) && !cross(p, q, c, d);
      });
      if (f === undefined) return;                         // done: nothing crosses p q
      flip(T, H, f);
    }
  }
}
