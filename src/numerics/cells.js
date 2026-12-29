// Strain rate, internal force and damping on the nodes, for the nodal scheme (model/nodal.js).
//
// Strain rate. The velocity is linear in each triangle, so the strain rate is constant
// there. A node gets the mean over its Voronoi cell,
//
//   ε̇_i = Σ_t w_i,t ε̇_t,   w_i,t = A_i,t / A_i
//
// where A_i,t is the share of cell i in triangle t, and A_i, the sum of these
// shares, the area of the cell (mesh/voronoi.js). In obtuse triangles a share can be
// negative, and then the damping (see below) could push where it should hold. So here
// every share is at least LEAST × the area of the triangle, at the expense of the others.
// The result is exact where the velocity is linear in space; a rigid rotation gives
// zero. In other flows the error falls in proportion to the mesh spacing.
//
// Force. The stress σ_i of a cell acts in its ice volume V_i, where it takes up the
// power V_i σ_i : ε̇_i. The forces of the ice on the nodes must give the same power,
// with the opposite sign, for any velocity of the nodes. So they are
//
//   F_j = −Σ_i V_i σ_i · Σ_t w_i,t ∇N_j,t
//
// with ∇N_j,t the gradient, in triangle t, of the function that is 1 at node j and
// 0 at the other corners. This is the transpose of the strain rate: the scheme
// neither makes nor loses energy. As in the element scheme, the force acts with the
// effective thickness (numerics/fem.js).
//
// Damping. Where nodes zigzag, the triangles around a node deform, but in the mean over
// its cell this cancels. The rheology does not feel such motion, and the ice would break in
// speckles instead of along lines. So a cell also holds back each of its triangles that
// deforms otherwise than the cell. With D the displacement of the nodes since the start of
// the time step, and ∇D_i its gradient in cell i, the mean of the ∇D_t as for the strain
// rate, σ_i gets in triangle t the additional stress
//
//   α E_i (∇D_t − ∇D_i)
//
// E_i is the elastic stiffness of the ice at the start of the step, from the rheology, and
// α the strength of the damping. Ice that deforms evenly feels nothing of it. Added up over
// the triangles, the force becomes
//
//   F_j = −Σ_i V_i (σ_i − α E_i ∇D_i) · Σ_t w_i,t ∇N_j,t − Σ_k K_jk D_k
//   K_jk = Σ_t (Σ_i w_i,t V_i α E_i) ∇N_j,t · ∇N_k,t
//
// that is, springs between neighbours, less the part that the cells feel themselves. (This is
// the stabilised nodal integration of Puso and Solberg, 2006, Int. J. Numer. Meth. Engng, 67,
// 841–867, doi:10.1002/nme.1651.) The energy in it is never negative, because no weight is, so
// it cannot set ice in motion. The forces of each cell add up to zero, and so do their torques.
//
// The ice edge. The velocity of open water is not solved, only smoothed out from
// the ice (fillOpenWater in physics/momentum.js). With it, cells at the ice edge
// would deform even where the ice drifts as one piece, and the water would hold the
// ice back. So triangles that touch open water are left out, and a cell at the ice edge
// gets the mean over the rest of its triangles.
//
// The coast is not open water but a wall at rest. The cells next to it end halfway, at
// a strip of open water along the coast (mesh/outline.js). A strip without stress would
// carry no load, and the nodes next to the coast would hardly feel it. So here these
// cells reach up to the coast: they fill the strip with their own ice and stress.
//
// Threads. Each thread has a range of the cells (model/nodalsteps.js). At its border, cells of
// other threads act on its nodes. So a thread adds up the forces of all cells that act on its
// nodes, its own and these, in the order of their numbers. One thread does the same, and so the
// results are the same to the last bit for any number of threads.
//
// Never take the divergence from the change of a cell's area instead: where
// nodes slide past each other, cells change their area although the ice neither
// opens nor closes (mesh/exchange.js).

// Smallest share of a cell in a triangle, in units of the triangle's area
const LEAST = 0.05;

// The weights w_i,t of the triangles in the means.
//   mesh   the triangulation (mesh/voronoi.js)
//   no     number of outline nodes. Their cells hold no ice: all weights are 0
//   water  per node: 1 if it is open water or on the open boundary
// Returns
//   weight one for each corner in mesh.tri, for the cell of the node at that corner;
//          0 for a cell with open water in each of its triangles
//   size   the areas A_i of the cells with their parts of the strip along the coast, m²
export function cellWeights({ tri, share }, no, water) {
  const n = water.length, weight = new Float64Array(tri.length), sum = new Float64Array(n), size = new Float64Array(n);
  const part = new Float64Array(3);
  for (let q = 0; q < tri.length; q += 3) {                // triangle with the corners q to q + 2
    const area = share[q] + share[q + 1] + share[q + 2], wet = water[tri[q]] || water[tri[q + 1]] || water[tri[q + 2]];
    let all = 0, strip = 0, cells = 3;
    for (let k = 0; k < 3; k++) all += part[k] = Math.max(share[q + k], LEAST * area);
    for (let k = 0; k < 3; k++) {
      part[k] *= area / all;
      if (tri[q + k] < no) { strip += part[k]; cells--; }  // the part of the corners on the coast goes to the others
    }
    for (let k = 0; k < 3; k++) {
      const i = tri[q + k];
      if (i < no) continue;
      if (!wet) sum[i] += weight[q + k] = part[k] + strip / cells;
      size[i] += wet ? part[k] : weight[q + k];
    }
  }
  for (let q = 0; q < tri.length; q++) if (weight[q] > 0) weight[q] /= sum[tri[q]];
  return { weight, size };
}

// Strain rate and force as sums over each cell i and the nodes around it: over the entries
// start[i] ≤ q < start[i + 1], for node j = list[q], first the node of the cell itself. The
// cell gets its strain rate from these nodes, and acts on them with the same coefficients:
//
//   ε̇11_i = Σ bx[q] u_j                 Fx_j −= V_i (bx[q] S11_i + by[q] S12_i) + spring[q] Dx_i
//   ε̇22_i = Σ by[q] v_j                 Fy_j −= V_i (bx[q] S21_i + by[q] S22_i) + spring[q] Dy_i
//   2 ε̇12_i = Σ (by[q] u_j + bx[q] v_j)     S = σ − stiff ∇D
//
// Cells of nodes on the outline and in open water have no entries. `spring` is, over all
// cells, the K of above (the row and the column of the same pair are equal).
//   x, y, mesh   the nodes and their triangulation
//   no, water    as in cellWeights
//   h            effective thickness of the cells, m
//   stiff        α E of the cells for the damping, Pa; none if left out. If D is a sum of
//                velocities, not yet multiplied by the sub-step, stiff must contain the sub-step
//   cells        if not all nodes are wanted: those with ice. Cell k is then that of node
//                cells[k], also in h, stiff and list. The coast is left out: it is at rest
//   make         makes an array of zeros, of the given type and length
export function cellOperator(x, y, mesh, no, water, h, stiff = null, cells = which(x.length, () => true), make = (Type, n) => new Type(n)) {
  const { tri, nb } = mesh, m = cells.length, { weight, size } = cellWeights(mesh, no, water), F = n => make(Float64Array, n);
  const number = new Int32Array(x.length).fill(-1), start = make(Int32Array, m + 1), volume = F(m);
  for (let k = 0; k < m; k++) { number[cells[k]] = k; volume[k] = size[cells[k]] * h[k]; }
  stiff ??= F(m);
  const list = make(Int32Array, m + nb.list.length);       // there may be fewer entries
  let end = 0;
  for (let k = 0; k < m; k++) {
    const i = cells[k];
    if (i >= no && !water[i]) {
      list[end++] = k;
      for (let q = nb.start[i]; q < nb.start[i + 1]; q++) { const j = number[nb.list[q]]; if (j >= 0) list[end++] = j; }
    }
    start[k + 1] = end;
  }
  const bx = F(end), by = F(end), spring = F(end), at = new Int32Array(3), gx = new Float64Array(3), gy = new Float64Array(3);
  for (let q = 0; q < tri.length; q += 3) {
    if (weight[q] === 0 && weight[q + 1] === 0 && weight[q + 2] === 0) continue;
    const a = tri[q], b = tri[q + 1], c = tri[q + 2];
    const f = 1 / ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a]));
    gx[0] = (y[b] - y[c]) * f; gx[1] = (y[c] - y[a]) * f; gx[2] = (y[a] - y[b]) * f;
    gy[0] = (x[c] - x[b]) * f; gy[1] = (x[a] - x[c]) * f; gy[2] = (x[b] - x[a]) * f;
    let hold = 0;                                          // stiffness × volume of the triangle, from its cells
    for (let k = 0; k < 3; k++) {
      at[k] = number[tri[q + k]];
      if (weight[q + k] > 0) hold += weight[q + k] * volume[at[k]] * stiff[at[k]];
    }
    for (let k = 0; k < 3; k++) {
      const i = at[k], w = weight[q + k];
      if (w === 0) continue;                               // on the outline
      for (let l = 0; l < 3; l++) {
        if (at[l] < 0) continue;                           // left out
        let e = start[i];
        while (list[e] !== at[l]) e++;
        bx[e] += w * gx[l]; by[e] += w * gy[l];
        spring[e] += hold * (gx[k] * gx[l] + gy[k] * gy[l]);
      }
    }
  }
  return { start, list, bx, by, spring, stiff, volume };
}

// The numbers i < n for which is(i) holds
export function which(n, is) {
  const out = new Int32Array(n);
  let m = 0;
  for (let i = 0; i < n; i++) if (is(i)) out[m++] = i;
  return out.subarray(0, m);
}

// The cells that act on the nodes from ≤ j < to
export function actingCells({ start, list }, from, to) {
  const acts = new Uint8Array(start.length - 1);
  for (let q = start[from]; q < start[to]; q++) acts[list[q]] = 1;     // two cells act on each other's node, or neither does
  return which(acts.length, i => acts[i]);
}

// Strain rate of the cells from ≤ i < to, 1/s, from the velocities u, v of the nodes; into exx, eyy,
// exy. The velocity gradient is added to `sum`, if there is one: ∂u/∂x, ∂u/∂y, ∂v/∂x, ∂v/∂y of each cell
export function cellStrainRate({ start, list, bx, by }, u, v, exx, eyy, exy, sum = null, from = 0, to = exx.length) {
  for (let i = from, q = start[from]; i < to; i++) {
    let ux = 0, uy = 0, vx = 0, vy = 0;
    for (const end = start[i + 1]; q < end; q++) {
      const j = list[q], uj = u[j], vj = v[j], gx = bx[q], gy = by[q];
      ux += gx * uj; uy += gy * uj; vx += gx * vj; vy += gy * vj;
    }
    exx[i] = ux; eyy[i] = vy; exy[i] = 0.5 * (uy + vx);
    if (sum) { const k = 4 * i; sum[k] += ux; sum[k + 1] += uy; sum[k + 2] += vx; sum[k + 3] += vy; }
  }
}

// Adds the force of the ice on each node, N, to fx, fy
//   sxx, syy, sxy   stress of the cells, Pa
//   Dx, Dy, sum     for the damping: displacement of the nodes, 0 on the outline, and its
//                   gradient in the cells as added up by cellStrainRate
//   cells           the cells that act, in the order of their numbers; all if left out
export function cellForce({ start, list, bx, by, spring, stiff, volume }, sxx, syy, sxy, Dx, Dy, sum, fx, fy, cells = which(sxx.length, () => true)) {
  for (let c = 0; c < cells.length; c++) {
    const i = cells[c], end = start[i + 1];
    let q = start[i];
    if (q === end) continue;
    const w = volume[i], a = stiff[i], k = 4 * i, dx = Dx[i], dy = Dy[i];
    const s11 = w * (sxx[i] - a * sum[k]), s12 = w * (sxy[i] - a * sum[k + 1]);
    const s21 = w * (sxy[i] - a * sum[k + 2]), s22 = w * (syy[i] - a * sum[k + 3]);
    for (; q < end; q++) {
      const j = list[q], gx = bx[q], gy = by[q], p = spring[q];
      fx[j] -= gx * s11 + gy * s12 + p * dx; fy[j] -= gx * s21 + gy * s22 + p * dy;
    }
  }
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
    const height = ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / Math.max(far(a, b), far(b, c), far(c, a));
    for (let k = q; k < q + 3; k++) alt[tri[k]] = Math.min(alt[tri[k]], height);
  }
  return { size, alt };
}
