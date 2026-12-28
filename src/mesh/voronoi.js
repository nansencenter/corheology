// Voronoi cells of the nodes inside a fixed outline, for the nodal scheme
// (model/nodal.js).
//
// The nodes are joined by a Delaunay triangulation, made anew every time step.
// It is only a helper: it tells which nodes are neighbours, and gives the area
// of each node's Voronoi cell, the part of the domain closer to this node than
// to any other. Nothing is stored on triangles.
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
// Softw. 17, 29–42), and edges around them are flipped until they are Delaunay
// again (a constrained Delaunay triangulation).

import Delaunator from '../vendor/delaunator.js';
import { orient2d } from '../vendor/orient2d.js';
import { nodeNeighbours } from '../numerics/fem.js';
import { OPEN } from './generate.js';

// Triangles between outline nodes only, with a smaller area than this (× h²),
// are dropped: three nodes on a straight coast, with no area but for rounding.
const NO_AREA = 1e-6;

// half-edges, as in Delaunator: half-edge e runs from node T[e] to T[next(e)]
// in triangle ⌊e / 3⌋; H[e] is its twin in the neighbouring triangle, or −1
const next = e => (e % 3 === 2 ? e - 2 : e + 1);
const prev = e => (e % 3 === 0 ? e + 2 : e - 1);

// Triangulate the nodes (x, y), outline nodes first (see outline.js). Returns
//   tri      node numbers, 3 per triangle inside the domain, counter-clockwise
//   nb       neighbours of each node: { start, list } (see numerics/fem.js)
//   area     area of each node's cell, m²
//   openNb   per node: 1 if a neighbour is on the open boundary
//   total    sum of the triangles' areas, m²
//   T, H, keep   all triangles as half-edges, and which are inside the domain
//   share    per half-edge e: the share of node T[e]'s cell in triangle ⌊e / 3⌋, m²
export function triangulate(x, y, outline) {
  const n = x.length, { no, h } = outline;
  const xy = new Float64Array(2 * n);
  // y mirrored: Delaunator's triangles are then counter-clockwise on the map
  for (let i = 0; i < n; i++) { xy[2 * i] = x[i]; xy[2 * i + 1] = -y[i]; }
  const { triangles: T, halfedges: H } = new Delaunator(xy);
  restoreOutline(T, H, x, y, outline);

  const keep = insideDomain(T, H, outline);
  let count = 0;
  for (let t = 0; t < keep.length; t++) {
    if (!keep[t]) continue;
    const a = T[3 * t], b = T[3 * t + 1], c = T[3 * t + 2];
    if (a < no && b < no && c < no
      && (x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a]) < 2 * NO_AREA * h * h) keep[t] = 0;
    else count++;
  }

  const area = new Float64Array(n), openNb = new Uint8Array(n), tri = new Uint32Array(3 * count);
  const share = new Float64Array(T.length);
  const isOpen = i => i < no && outline.type[i] === OPEN;
  // is half-edge e on the outline (nothing inside the domain beyond it)?
  const outer = e => H[e] < 0 || !keep[(H[e] / 3) | 0];
  const w = new Float64Array(3);
  let total = 0, k = 0;
  for (let t = 0; t < keep.length; t++) {
    if (!keep[t]) continue;
    const e = 3 * t, a = T[e], b = T[e + 1], c = T[e + 2];
    tri[k++] = a; tri[k++] = b; tri[k++] = c;
    total += shares(x, y, a, b, c, outer(e + 1), outer(e + 2), outer(e), w);
    share[e] = w[0]; share[e + 1] = w[1]; share[e + 2] = w[2];
    area[a] += w[0]; area[b] += w[1]; area[c] += w[2];
    if (isOpen(a) || isOpen(b) || isOpen(c)) openNb[a] = openNb[b] = openNb[c] = 1;
  }

  return { tri, nb: nodeNeighbours(tri, n), area, openNb, total, T, H, keep, share };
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
export function cellPolygons(x, y, { T, H, keep }, { no, from }) {
  const n = x.length, start = new Int32Array(n + 1);
  const most = T.length + from.length;                     // corners: one per triangle and node, or two
  const px = new Float32Array(most), py = new Float32Array(most), side = new Uint8Array(most);
  const at = new Int32Array(n).fill(-1);                   // a half-edge that starts at each node
  for (let e = 0; e < T.length; e++) if (keep[(e / 3) | 0]) at[T[e]] = e;
  let k = 0;
  for (let i = 0; i < n; i++) {
    start[i] = k;
    if (i < no || at[i] < 0) continue;
    let e = at[i];
    do {                                                   // triangles i, a, b around the node
      const a = T[next(e)], b = T[prev(e)], facing = next(e);
      const ax = x[a] - x[i], ay = y[a] - y[i], bx = x[b] - x[i], by = y[b] - y[i];
      const a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, d = ax * bx + ay * by;
      if (d < 0 && (H[facing] < 0 || !keep[(H[facing] / 3) | 0])) {
        // points of outline edge a b as far from a (from b) as from the node
        const ta = a2 / (2 * (a2 - d)), tb = b2 / (2 * (b2 - d));
        px[k] = x[a] + ta * (bx - ax); py[k++] = y[a] + ta * (by - ay);
        px[k] = x[b] + tb * (ax - bx); py[k++] = y[b] + tb * (ay - by);
      } else {
        const q = 1 / (2 * (ax * by - ay * bx));
        px[k] = x[i] + (by * a2 - ay * b2) * q; py[k++] = y[i] + (ax * b2 - bx * a2) * q;
      }
      side[k - 1] = b < no || b > i ? 1 : 0;               // shared with cell b
      e = H[prev(e)];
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

// Put missing outline edges back into the triangulation T, H (in place).
function restoreOutline(T, H, x, y, outline) {
  const { no, from, to } = outline, found = new Uint8Array(from.length);
  for (let e = 0; e < T.length; e++) {
    if (T[e] >= no) continue;
    const k = outline.edge(T[e], T[next(e)]);
    if (k >= 0) found[k] = 1;
  }
  const changed = [];                                      // half-edges of the triangles that change
  for (let k = 0; k < from.length; k++) if (!found[k]) insertEdge(from[k], to[k]);

  // flip the edges around until they are Delaunay again: the angles that face
  // an edge add up to at most 180°, i.e. the sum of their cotangents is ≥ 0
  for (let guard = 0; changed.length && guard < 1e4; guard++) {
    const e = changed.pop();
    if (H[e] < 0 || outline.edge(T[e], T[next(e)]) >= 0 || outline.edge(T[next(e)], T[e]) >= 0) continue;
    if (cotFacing(e) + cotFacing(H[e]) < -1e-9) flip(e);
  }

  function cotFacing(e) {
    const a = T[e], b = T[next(e)], c = T[prev(e)];
    const ax = x[a] - x[c], ay = y[a] - y[c], bx = x[b] - x[c], by = y[b] - y[c];
    return (ax * bx + ay * by) / (ax * by - ay * bx);
  }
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
      flip(f);
    }
  }

  // swap the diagonal of the two triangles at half-edge a (as Delaunator does)
  function flip(a) {
    const b = H[a], al = next(a), ar = prev(a), bl = prev(b), br = next(b);
    const Ha = H[bl], Hb = H[ar];
    T[a] = T[bl]; T[b] = T[ar];
    link(a, Ha); link(b, Hb); link(ar, bl);
    changed.push(a, al, b, br);
  }
  function link(a, b) { H[a] = b; if (b >= 0) H[b] = a; }
}
