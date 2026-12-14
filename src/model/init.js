// Initial ice on the mesh, sampled from gridded SIC and SIT.
//
// Each triangle is sampled at 7 points (centroid, 3 points towards the
// corners, 3 edge midpoints) and averaged over the points that fall on water.
//   c = mean SIC / 100; below 1 % the triangle starts as open water.
//   h = c × ice thickness, where ice thickness is the mean SIT over samples
//       with SIT > 0, and at least `hMin` (SIC may see thin ice that the
//       thickness product reports as 0).
// h is the effective thickness (ice volume per unit area), as in neXtSIM.

import { LAND } from '../geo/grid.js';

const BARY = [[1 / 3, 1 / 3, 1 / 3],
  [2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3],
  [1 / 2, 1 / 2, 0], [0, 1 / 2, 1 / 2], [1 / 2, 0, 1 / 2]];

export function initialIce(mesh, sic, sit, { hMin = 0.1 } = {}) {
  const { x, y, tri } = mesh;
  const ne = tri.length / 3;
  const c = new Float64Array(ne), h = new Float64Array(ne);
  for (let e = 0; e < ne; e++) {
    const a = tri[3 * e], b = tri[3 * e + 1], d = tri[3 * e + 2];
    let cs = 0, cn = 0, ts = 0, tn = 0;
    for (const [wa, wb, wd] of BARY) {
      const px = wa * x[a] + wb * x[b] + wd * x[d], py = wa * y[a] + wb * y[b] + wd * y[d];
      const s = sampleNearest(sic, sic.sic, px, py);
      if (s !== undefined && s !== LAND) { cs += s; cn++; }
      const t = sampleNearest(sit, sit.values, px, py);
      if (t > 0) { ts += t; tn++; }
    }
    const ce = cn ? cs / cn / 100 : 0;
    if (ce < 0.01) continue;
    c[e] = Math.min(1, ce);
    h[e] = c[e] * Math.max(hMin, tn ? ts / tn : 0);
  }
  return { c, h };
}

function sampleNearest(grid, values, px, py) {
  const i = Math.round((px - grid.x0) / grid.dx), j = Math.round((grid.y0 - py) / grid.dx);
  if (i < 0 || j < 0 || i >= grid.nx || j >= grid.ny) return undefined;
  return values[j * grid.nx + i];
}
