// Strain rate and internal force on the nodes, for the nodal scheme (model/nodal.js).
//
// Strain rate. The velocity is linear in each triangle, so the strain rate is constant
// there. A node gets the mean over its Voronoi cell,
//
//   ε̇_i = Σ_t w_i,t ε̇_t,   w_i,t = A_i,t / A_i
//
// where A_i,t is the share of cell i in triangle t, and A_i, the sum of these
// shares, the area of the cell (mesh/voronoi.js). Shares can be negative. The
// result is exact where the velocity is linear in space; a rigid rotation gives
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
// The ice edge. The velocity of open water is not solved, only smoothed out from
// the ice (fillOpenWater in physics/momentum.js). With it, cells at the ice edge
// would deform even where the ice drifts as one piece, and the water would hold the
// ice back. So triangles that touch open water are left out. A cell at the ice edge
// gets the mean over the rest of its triangles, weighted by their areas: some of the
// shares are missing, and the others could add up to zero.
//
// The coast is not open water but a wall at rest. The cells next to it end halfway, at
// a strip of open water along the coast (mesh/outline.js). A strip without stress would
// carry no load, and the nodes next to the coast would hardly feel it. So here these
// cells reach up to the coast: they fill the strip with their own ice and stress.
//
// Never take the divergence from the change of a cell's area instead: where
// nodes slide past each other, cells change their area although the ice neither
// opens nor closes (mesh/exchange.js).

// The weights w_i,t of the triangles in the means.
//   mesh   the triangulation (mesh/voronoi.js)
//   no     number of outline nodes. Their cells hold no ice: all weights are 0
//   water  per node: 1 if it is open water or on the open boundary
// Returns
//   weight one for each corner in mesh.tri, for the cell of the node at that corner;
//          0 for a cell with open water in each of its triangles
//   size   the areas of the cells with their parts of the strip along the coast, m²
export function cellWeights({ tri, share, area }, no, water) {
  const n = water.length, weight = new Float64Array(tri.length), sum = new Float64Array(n), size = area.slice();
  const wet = q => water[tri[q]] || water[tri[q + 1]] || water[tri[q + 2]];   // triangle with the corners q to q + 2
  const edge = new Uint8Array(n);                          // cells at the ice edge
  for (let q = 0; q < tri.length; q += 3) if (wet(q)) edge[tri[q]] = edge[tri[q + 1]] = edge[tri[q + 2]] = 1;
  for (let q = 0; q < tri.length; q += 3) {
    if (wet(q)) continue;
    let strip = 0, cells = 3;                              // the share of the corners on the coast goes to the others
    for (let k = q; k < q + 3; k++) if (tri[k] < no) { strip += share[k]; cells--; }
    for (let k = q; k < q + 3; k++) {
      const i = tri[k];
      if (i < no) continue;
      weight[k] = edge[i] ? share[q] + share[q + 1] + share[q + 2] : share[k] + strip / cells;
      sum[i] += weight[k]; size[i] += strip / cells;
    }
  }
  for (let q = 0; q < tri.length; q++) if (weight[q] !== 0) weight[q] /= sum[tri[q]];
  return { weight, size };
}

// Strain rate and force as sums over each node i and its neighbours: over the entries
// start[i] ≤ q < start[i + 1], for node j = list[q], the node itself first,
//
//   ε̇11 = Σ bx[q] u_j                     Fx = −Σ (tx[q] σ11_j + ty[q] σ12_j)
//   ε̇22 = Σ by[q] v_j                     Fy = −Σ (tx[q] σ12_j + ty[q] σ22_j)
//   2 ε̇12 = Σ (by[q] u_j + bx[q] v_j)
//
// Nodes on the outline and in open water have no entries.
//   x, y, mesh   the nodes and their triangulation
//   no, water    as in cellWeights
//   h            effective thickness of the cells, m
export function cellOperator(x, y, mesh, no, water, h) {
  const { tri, nb } = mesh, n = x.length, { weight, size } = cellWeights(mesh, no, water);
  const start = new Int32Array(n + 1);
  for (let i = 0; i < n; i++) start[i + 1] = start[i] + (i < no || water[i] ? 0 : 1 + nb.start[i + 1] - nb.start[i]);
  const F = () => new Float64Array(start[n]), list = new Int32Array(start[n]), bx = F(), by = F(), tx = F(), ty = F();
  for (let i = no; i < n; i++) {
    if (water[i]) continue;
    list[start[i]] = i;
    for (let q = start[i] + 1, k = nb.start[i]; q < start[i + 1]; q++, k++) list[q] = nb.list[k];
  }
  const gx = new Float64Array(3), gy = new Float64Array(3);
  for (let q = 0; q < tri.length; q += 3) {
    if (weight[q] === 0 && weight[q + 1] === 0 && weight[q + 2] === 0) continue;
    const a = tri[q], b = tri[q + 1], c = tri[q + 2];
    const f = 1 / ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a]));
    gx[0] = (y[b] - y[c]) * f; gx[1] = (y[c] - y[a]) * f; gx[2] = (y[a] - y[b]) * f;
    gy[0] = (x[c] - x[b]) * f; gy[1] = (x[a] - x[c]) * f; gy[2] = (x[b] - x[a]) * f;
    for (let k = 0; k < 3; k++) {
      const i = tri[q + k], w = weight[q + k];
      if (i < no) continue;
      for (let m = 0; m < 3; m++) {                        // cell i and node j, and the other way round
        const j = tri[q + m], volume = weight[q + m] * size[j] * h[j];
        let e = start[i];
        while (list[e] !== j) e++;
        bx[e] += w * gx[m]; by[e] += w * gy[m];
        tx[e] += volume * gx[k]; ty[e] += volume * gy[k];
      }
    }
  }
  return { start, list, bx, by, tx, ty };
}

// Strain rate of each node's cell, 1/s, from the velocities u, v of the nodes; into exx, eyy, exy
export function cellStrainRate({ start, list, bx, by }, u, v, exx, eyy, exy) {
  for (let i = 0, q = 0; i < exx.length; i++) {
    let xx = 0, yy = 0, xy = 0;
    for (const end = start[i + 1]; q < end; q++) {
      const j = list[q], uj = u[j], vj = v[j], gx = bx[q], gy = by[q];
      xx += gx * uj; yy += gy * vj; xy += gy * uj + gx * vj;
    }
    exx[i] = xx; eyy[i] = yy; exy[i] = 0.5 * xy;
  }
}

// Force of the ice on each node, N, from the stress of the cells, Pa; into fx, fy
export function cellForce({ start, list, tx, ty }, sxx, syy, sxy, fx, fy) {
  for (let i = 0, q = 0; i < fx.length; i++) {
    let X = 0, Y = 0;
    for (const end = start[i + 1]; q < end; q++) {
      const j = list[q], gx = tx[q], gy = ty[q];
      X += gx * sxx[j] + gy * sxy[j]; Y += gx * sxy[j] + gy * syy[j];
    }
    fx[i] = -X; fy[i] = -Y;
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
