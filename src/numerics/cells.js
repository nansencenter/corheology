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
// The result is exact where the velocity is linear in space; a rigid rotation
// gives zero. In other flows the error falls in proportion to the mesh spacing.
//
// Never take the divergence from the change of a cell's area instead: where
// nodes slide past each other, cells change their area although the ice neither
// opens nor closes (mesh/exchange.js).

import { strainRate } from './fem.js';

// Strain rate of each node's cell, 1/s, from the velocities u, v of the nodes.
//   mesh   the triangulation (mesh/voronoi.js)
//   g      the geometry of its triangles mesh.tri (fem.js)
//   no     number of outline nodes. Their cells hold no ice and get 0
//   t      { exx, eyy, exy }: takes the strain rate of each triangle
//   exx, eyy, exy   take the result, one value per node
export function cellStrainRate(u, v, mesh, g, no, t, exx, eyy, exy) {
  const { tri, T, keep, share, area } = mesh;
  strainRate(u, v, tri, g, t.exx, t.eyy, t.exy);
  exx.fill(0); eyy.fill(0); exy.fill(0);
  for (let e = 0, k = 0; e < T.length; e += 3) {           // k: number of the triangle in tri
    if (!keep[e / 3]) continue;
    const xx = t.exx[k], yy = t.eyy[k], xy = t.exy[k++];
    for (let q = e; q < e + 3; q++) {
      const i = T[q], w = share[q];
      exx[i] += w * xx; eyy[i] += w * yy; exy[i] += w * xy;
    }
  }
  for (let i = 0; i < area.length; i++) {
    const f = i < no ? 0 : 1 / area[i];
    exx[i] *= f; eyy[i] *= f; exy[i] *= f;
  }
}
