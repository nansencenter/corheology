// Strain rate on the nodes, for the nodal scheme (model/nodal.js).
//
// The velocity is linear in each triangle, so the strain rate is constant there
// (fem.js). A node gets the mean over its Voronoi cell,
//
//   ε̇_i = Σ_t A_i,t ε̇_t / A_i
//
// where A_i,t is the share of cell i in triangle t, and A_i, the sum of these
// shares, the area of the cell (mesh/voronoi.js). Shares can be negative.
//
// The ice edge. The velocity of open water is not solved, only smoothed out from
// the ice (fillOpenWater in physics/momentum.js). With it, cells at the ice edge
// would deform even where the ice drifts as one piece, and with a rheology the
// water would hold the ice back. So triangles that touch open water are left out.
// A cell at the ice edge gets the mean over the rest of its triangles, weighted
// by their areas: some of the shares are missing, and the others could add up to
// zero. The coast is not open water but a wall at rest.
//
// The result is exact where the velocity is linear in space; a rigid rotation
// gives zero. In other flows the error falls in proportion to the mesh spacing.
//
// Never take the divergence from the change of a cell's area instead: where
// nodes slide past each other, cells change their area although the ice neither
// opens nor closes (mesh/exchange.js).

import { strainRate } from './fem.js';

// The weights of the triangles in these means, A_i,t / A_i away from the ice edge:
// one for each corner in mesh.tri, for the cell of the node at that corner.
//   mesh   the triangulation (mesh/voronoi.js)
//   no     number of outline nodes. Their cells hold no ice: all weights are 0
//   water  per node: 1 if it is open water or on the open boundary
// The weights are also 0 for a cell with open water in each of its triangles.
export function cellWeights({ tri, T, keep, share }, no, water) {
  const n = water.length, weight = new Float64Array(tri.length), sum = new Float64Array(n);
  const wet = q => water[tri[q]] || water[tri[q + 1]] || water[tri[q + 2]];   // triangle with the corners q to q + 2
  const edge = new Uint8Array(n);                          // cells at the ice edge
  for (let q = 0; q < tri.length; q += 3) if (wet(q)) edge[tri[q]] = edge[tri[q + 1]] = edge[tri[q + 2]] = 1;
  for (let e = 0, q = 0; e < T.length; e += 3) {           // tri lists the triangles of T that are inside the domain
    if (!keep[e / 3]) continue;
    const size = share[e] + share[e + 1] + share[e + 2];   // area of the triangle
    if (!wet(q)) for (let k = 0; k < 3; k++) {
      const i = tri[q + k];
      if (i < no) continue;
      weight[q + k] = edge[i] ? size : share[e + k];
      sum[i] += weight[q + k];
    }
    q += 3;
  }
  for (let q = 0; q < tri.length; q++) if (weight[q] !== 0) weight[q] /= sum[tri[q]];
  return weight;
}

// Strain rate of each node's cell, 1/s, from the velocities u, v of the nodes.
//   tri, weight   triangles and their weights (cellWeights)
//   g      the geometry of the triangles (fem.js)
//   t      { exx, eyy, exy }: takes the strain rate of each triangle
//   exx, eyy, exy   take the result, one value per node
export function cellStrainRate(u, v, tri, weight, g, t, exx, eyy, exy) {
  strainRate(u, v, tri, g, t.exx, t.eyy, t.exy);
  exx.fill(0); eyy.fill(0); exy.fill(0);
  for (let e = 0, q = 0; q < tri.length; e++) {
    const xx = t.exx[e], yy = t.eyy[e], xy = t.exy[e];
    for (const end = q + 3; q < end; q++) {
      const i = tri[q], w = weight[q];
      exx[i] += w * xx; eyy[i] += w * yy; exy[i] += w * xy;
    }
  }
}
