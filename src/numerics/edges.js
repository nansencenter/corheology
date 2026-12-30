// Strain rate, stress and force at the edges between neighbouring cells, for the nodal scheme
// (model/nodal.js).
//
// An edge joins two neighbouring nodes, a and b. It stands for a third of the area of each of the
// two triangles beside it, a b c and b a d; the other thirds belong to their other edges:
//
//         c
//        / \
//       a---b          c is on the left when going from a to b
//        \ /
//         d
//
// Strain rate. The velocity is linear in each triangle. An edge gets the mean of the velocity
// gradients in its two triangles, weighted by their areas. It depends on two differences only,
// along the edge and across it (Gauss' theorem for the quadrilateral a d b c, of the area A):
//
//   ∇u = g1 (u_b − u_a) + g2 (u_c − u_d)
//   g1 = (y_c − y_d, x_d − x_c) / 2A,   g2 = (y_a − y_b, x_b − x_a) / 2A
//
// This is exact where the velocity is linear in space; a rigid rotation gives zero. In other flows
// the error falls in proportion to the mesh spacing.
//
// Why at the edges. Where nodes zigzag, rows of them move to the right and to the left in turn, and
// the strips of triangles between the rows are sheared to the right and to the left in turn. Half of
// a Voronoi cell lies in one strip and half in the next, so the mean over the cell is zero: stress in
// the cells would not resist, and the ice would break in speckles. The two triangles beside an edge
// that joins two rows lie in the same strip. This edge feels all of it, and resists. (Liu et al.,
// 2009, J. Sound Vib., 320, 1100–1130, doi:10.1016/j.jsv.2008.08.027, use such regions for solids.)
//
// Force. The stress σ of an edge acts in the ice volume V of its region, where it takes up the power
// V σ : ε̇. The forces on the nodes must give the same power, with the opposite sign, for any velocity
// of the nodes. So each of the two differences pulls its two nodes together, or pushes them apart:
//
//   F_b = −F_a = −V σ·g1,   F_c = −F_d = −V σ·g2
//
// This is the transpose of the strain rate: the scheme neither makes nor loses energy or momentum. As
// in the element scheme, the force acts with the effective thickness (numerics/fem.js), here with the
// mean of the two cells.
//
// Cells. An edge belongs to the cells of its two nodes, half to each. A cell gets the mean over its
// edges, weighted by ice volume.
//
// The ice edge. The velocity of open water is not solved, only smoothed out from the ice (fillOpenWater
// in physics/momentum.js). With it, the ice edge would deform even where the ice drifts as one piece,
// and the water would hold the ice back. So triangles that touch open water are left out. An edge that
// has one triangle left takes it alone; the middle between a and b is then in the place of d.
//
// The coast is not open water but a wall at rest. The cells next to it end halfway, at a strip of open
// water along the coast (mesh/outline.js). A strip without stress would carry no load, and the nodes
// next to the coast would hardly feel it. So here these cells reach up to the coast: an edge with one
// node on the coast belongs to the cell of the other node alone, and an edge with both nodes on the
// coast to the cells of c and d.
//
// Threads. Each thread has a range of the edges, and a range of the nodes with their cells
// (model/nodalsteps.js). For each node it adds up the force of the edges around, and for each cell
// the stress of its edges, in the order of a list. So the results are the same to the last bit for any
// number of threads. (To add the force of one edge after the other to its nodes is not faster.)
//
// Never take the divergence from the change of a cell's area instead: where nodes slide past each other,
// cells change their area although the ice neither opens nor closes (mesh/exchange.js).

import { next, prev } from '../mesh/flips.js';

// The edges of the ice, for the functions below:
//   node     a, b, c, d of each edge. −1 in the place of d: the middle between a and b
//   pair     its two cells; twice the same if it belongs to one alone
//   grad     g1 and g2 of above, 1/m
//   volume   ice volume of its region, m³
//   ends     the nodes a and b with their numbers in x, y (see `cells`)
//   side     per half-edge of the mesh (mesh/flips.js), that is, per side of each triangle: the number of its edge.
//            −1 if it has none, and in triangles that touch open water
// and the edges around each node i, list[q] for start[i] ≤ q < start[i + 1]:
//   bx, by   the force on the node is −Σ (bx σ11 + by σ12, bx σ12 + by σ22)
//   weight   the edges up to own[i] (q < own[i]) belong to its cell: their weights in the mean
// The edges are in the order of their first cell. Arguments:
//   x, y, mesh   the nodes and their triangulation (mesh/voronoi.js)
//   no           number of outline nodes; they come first
//   water        per node: 1 if it is open water or on the open boundary
//   h            effective thickness of the cells, m
//   cells        if not all nodes are wanted: those with ice. Cell k is then that of node cells[k], also in h.
//                All nodes on the coast get the number cells.length, one more than the last: velocities
//                need a 0 there
//   make         makes an array of zeros, of the given type and length
export function edgeOperator(x, y, { tri, twin }, no, water, h, cells = null, make = (Type, n) => new Type(n)) {
  const m = cells ? cells.length : x.length, number = new Int32Array(x.length).fill(m), sort = new Int32Array(m + 1);
  for (let i = 0; i < m; i++) number[cells ? cells[i] : i] = i;
  const dry = e => { const t = e - e % 3; return !(water[tri[t]] || water[tri[t + 1]] || water[tri[t + 2]]); };

  // each edge once, as the half-edge a → b that has the triangle a b c on its left; its cells are those of
  // nodes p and q. First count the edges of each cell, then put them in order
  const half = new Int32Array(tri.length), cell = new Int32Array(2 * tri.length);
  let n = 0;
  for (let e = 0; e < tri.length; e++) {
    const t = twin[e];
    if (t >= 0 && t < e) continue;
    const left = dry(e), right = t >= 0 && dry(t);
    if (!left && !right) continue;
    const g = left ? e : t, a = tri[g], b = tri[next(g)], c = tri[prev(g)], d = left && right ? tri[prev(t)] : c;
    const [p, q] = a >= no || b >= no ? [a, b] : [c, d];
    if (p < no && q < no) continue;                        // between nodes on the coast only
    const one = number[p < no ? q : p], two = number[q < no ? p : q];
    half[n] = g; cell[2 * n] = one; cell[2 * n + 1] = two;
    sort[Math.min(one, two) + 1]++;
    n++;
  }
  for (let i = 0; i < m; i++) sort[i + 1] += sort[i];

  const F = n => make(Float64Array, n), I = n => make(Int32Array, n);
  const node = I(4 * n), pair = I(2 * n), grad = F(4 * n), volume = F(n), ends = new Int32Array(2 * n);
  const side = new Int32Array(tri.length).fill(-1);
  const start = I(m + 1), own = I(m);
  for (let k = 0; k < n; k++) {
    const one = cell[2 * k], two = cell[2 * k + 1], e = sort[Math.min(one, two)]++, q = 4 * e;
    const g = half[k], t = twin[g], a = tri[g], b = tri[next(g)], c = tri[prev(g)], d = t >= 0 && dry(t) ? tri[prev(t)] : -1;
    const xd = d < 0 ? (x[a] + x[b]) / 2 : x[d], yd = d < 0 ? (y[a] + y[b]) / 2 : y[d];
    const A2 = (x[b] - x[a]) * (y[c] - yd) - (x[c] - xd) * (y[b] - y[a]);   // 2 × the area of the quadrilateral
    node[q] = number[a]; node[q + 1] = number[b]; node[q + 2] = number[c]; node[q + 3] = d < 0 ? -1 : number[d];
    pair[2 * e] = one; pair[2 * e + 1] = two;
    grad[q] = (y[c] - yd) / A2; grad[q + 1] = (xd - x[c]) / A2;
    grad[q + 2] = (y[a] - y[b]) / A2; grad[q + 3] = (x[b] - x[a]) / A2;
    volume[e] = A2 / 6 * (h[one] + h[two]) / 2;
    ends[2 * e] = a; ends[2 * e + 1] = b;
    side[g] = e; if (d >= 0) side[t] = e;
    own[one]++; if (two !== one) own[two]++;
    for (let r = q; r < q + 4; r++) if (node[r] >= 0 && node[r] < m) start[node[r] + 1]++;
  }

  // the edges around the nodes. own and rest: places for the next edge that belongs to the cell, or does not
  for (let i = 0; i < m; i++) start[i + 1] += start[i];
  const rest = own.map((k, i) => start[i] + k), size = start[m];
  const list = I(size), bx = F(size), by = F(size), weight = F(size);
  for (let i = 0; i < m; i++) own[i] = start[i];
  for (let e = 0; e < n; e++) {
    const V = volume[e], one = pair[2 * e], two = pair[2 * e + 1], o = 4 * e, mid = node[o + 3] < 0 ? 0.5 : 0;
    for (let k = 0; k < 4; k++) {
      const i = node[o + k];
      if (i < 0 || i >= m) continue;
      const mine = i === one || i === two, q = mine ? own[i]++ : rest[i]++;
      // the force is −Σ σ·(w1 g1 + w2 g2)
      const w1 = k === 0 ? -V : k === 1 ? V : 0, w2 = k === 2 ? V : k === 3 ? -V : -mid * V;
      list[q] = e; bx[q] = w1 * grad[o] + w2 * grad[o + 2]; by[q] = w1 * grad[o + 1] + w2 * grad[o + 3];
      if (mine) weight[q] = one === two ? 2 * V : V;       // an edge of two cells belongs half to each
    }
  }
  for (let i = 0; i < m; i++) {
    let all = 0;
    for (let q = start[i]; q < own[i]; q++) all += weight[q];
    for (let q = start[i]; q < own[i]; q++) weight[q] /= all;
  }
  return { node, pair, grad, volume, ends, side, start, own, list, bx, by, weight };
}

// Strain rate of the edges from ≤ e < to, 1/s, from the velocities u, v of the nodes; into exx, eyy, exy,
// the first one at index 0
export function edgeStrainRate({ node, grad }, u, v, exx, eyy, exy, from = 0, to = node.length / 4) {
  for (let e = from, k = 0; e < to; e++, k++) {
    const q = 4 * e, a = node[q], b = node[q + 1], c = node[q + 2], d = node[q + 3];
    const ua = u[a], ub = u[b], va = v[a], vb = v[b];
    const du = ub - ua, eu = u[c] - (d < 0 ? 0.5 * (ua + ub) : u[d]);   // along the edge, and across it
    const dv = vb - va, ev = v[c] - (d < 0 ? 0.5 * (va + vb) : v[d]);
    const g1x = grad[q], g1y = grad[q + 1], g2x = grad[q + 2], g2y = grad[q + 3];
    exx[k] = g1x * du + g2x * eu;
    eyy[k] = g1y * dv + g2y * ev;
    exy[k] = 0.5 * (g1y * du + g2y * eu + g1x * dv + g2x * ev);
  }
}

// Force of the ice on the nodes from ≤ i < to, N, from the stress of the edges, Pa; into fx, fy
export function nodeForce({ start, list, bx, by }, sxx, syy, sxy, fx, fy, from = 0, to = start.length - 1) {
  for (let i = from, q = start[from]; i < to; i++) {
    let X = 0, Y = 0;
    for (const end = start[i + 1]; q < end; q++) {
      const e = list[q], gx = bx[q], gy = by[q], s = sxy[e];
      X -= gx * sxx[e] + gy * s; Y -= gx * s + gy * syy[e];
    }
    fx[i] = X; fy[i] = Y;
  }
}

// Means over the edges of each cell from ≤ i < to: of the values a of the edges, into A
export function cellMean({ start, own, list, weight }, a, A, from = 0, to = own.length) {
  for (let i = from; i < to; i++) {
    let x = 0;
    for (let q = start[i]; q < own[i]; q++) x += weight[q] * a[list[q]];
    A[i] = x;
  }
}
// The same for the three parts of the stress at once, which is faster
export function cellStress({ start, own, list, weight }, sxx, syy, sxy, A, B, C, from, to) {
  for (let i = from; i < to; i++) {
    let x = 0, y = 0, z = 0;
    for (let q = start[i], end = own[i]; q < end; q++) {
      const e = list[q], w = weight[q];
      x += w * sxx[e]; y += w * syy[e]; z += w * sxy[e];
    }
    A[i] = x; B[i] = y; C[i] = z;
  }
}

// Mean over the two cells of each edge from ≤ e < to: of the values a of the cells, into out, the first one
// at index 0
export function edgeMean({ pair }, a, out, from = 0, to = pair.length / 2) {
  for (let e = from, k = 0; e < to; e++, k++) out[k] = 0.5 * (a[pair[2 * e]] + a[pair[2 * e + 1]]);
  return out;
}

// Evens out the stress of broken ice. Neighbouring edges with different damage differ in stiffness. They deform
// together, so the stiffer one takes more of the stress. The nodes hardly feel these differences, because most of
// them cancel in the sum around a node. So nothing else takes them away, and the stress gets noisy.
//
// In each triangle, the stress of each edge moves towards the mean of the three. The weights are ice volume ×
// damage d: whole ice takes no part, and the volume mean of the stress stays the same. An edge has two triangles; with
// both, it goes `part` × d of the way. The new stress is a mean of old ones, so if they are all inside the
// Mohr–Coulomb envelope, it is too: this does not break ice. The damage stays as it is.
//   d        damage per edge, 0..1
//   stress   its three parts, per edge: a list of arrays, which are changed
export function evenOutStress({ volume, side }, d, stress, part) {
  const n = volume.length, change = new Float64Array(n);
  for (const s of stress) {
    change.fill(0);
    for (let t = 0; t < side.length; t += 3) {
      let all = 0, sum = 0;
      for (let q = t; q < t + 3; q++) {
        const e = side[q];
        if (e >= 0) { const w = volume[e] * d[e]; all += w; sum += w * s[e]; }
      }
      if (!(all > 0)) continue;
      for (let q = t; q < t + 3; q++) { const e = side[q]; if (e >= 0) change[e] += 0.5 * part * d[e] * (sum / all - s[e]); }
    }
    for (let e = 0; e < n; e++) s[e] += change[e];
  }
}

// The numbers i < n for which is(i) holds
export function which(n, is) {
  const out = new Int32Array(n);
  let m = 0;
  for (let i = 0; i < n; i++) if (is(i)) out[m++] = i;
  return out.subarray(0, m);
}

// The place in the lists of neighbours nb (mesh/voronoi.js) that stands for the edge between nodes i and j,
// the same for j and i; −1 if they are not neighbours. A node without a number (−1) has none
export function edgeAt({ start, list }, i, j) {
  const a = Math.min(i, j), b = Math.max(i, j);
  if (a >= 0) for (let q = start[a]; q < start[a + 1]; q++) if (list[q] === b) return q;
  return -1;
}

// Two sizes of each cell, m, for the rheology:
//   size   mean distance of the node to its neighbours
//   alt    smallest altitude of the triangles around it: what a wave must cross in a sub-step
export function cellSizes(x, y, { tri, nb: { start, list } }) {
  const n = x.length, size = new Float64Array(n), alt = new Float64Array(n).fill(Infinity);
  const far = (i, j) => Math.sqrt((x[j] - x[i]) ** 2 + (y[j] - y[i]) ** 2);
  for (let i = 0; i < n; i++) {
    for (let q = start[i]; q < start[i + 1]; q++) size[i] += far(i, list[q]);
    size[i] /= start[i + 1] - start[i];
  }
  for (let q = 0; q < tri.length; q += 3) {
    const a = tri[q], b = tri[q + 1], c = tri[q + 2];
    const area2 = (x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a]);   // 2 × the area
    const height = area2 / Math.max(far(a, b), far(b, c), far(c, a));
    for (let k = q; k < q + 3; k++) alt[tri[k]] = Math.min(alt[tri[k]], height);
  }
  return { size, alt };
}
