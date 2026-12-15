// Linear (P1) finite elements on triangles: velocities live on nodes,
// stress and ice properties live on elements, as in neXtSIM.
//
// For a counter-clockwise triangle (a, b, c) with area A, the shape-function
// gradients are constant:  dN_a/dx = (y_b - y_c) / 2A,  dN_a/dy = (x_c - x_b) / 2A,
// and cyclically for b and c.

// Element areas and shape-function gradients for the current node positions.
// Writes into `g` = { area, nx, ny } (nx, ny: 3 values per element).
export function geometry(x, y, tri, g) {
  const ne = tri.length / 3;
  for (let e = 0; e < ne; e++) {
    const a = tri[3 * e], b = tri[3 * e + 1], c = tri[3 * e + 2];
    const A = ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2;
    g.area[e] = A;
    const k = 1 / (2 * A);
    g.nx[3 * e] = (y[b] - y[c]) * k; g.ny[3 * e] = (x[c] - x[b]) * k;
    g.nx[3 * e + 1] = (y[c] - y[a]) * k; g.ny[3 * e + 1] = (x[a] - x[c]) * k;
    g.nx[3 * e + 2] = (y[a] - y[b]) * k; g.ny[3 * e + 2] = (x[b] - x[a]) * k;
  }
}

// Strain rate per element from node velocities (1/s).
export function strainRate(u, v, tri, g, exx, eyy, exy) {
  const ne = tri.length / 3;
  for (let e = 0; e < ne; e++) {
    let xx = 0, yy = 0, xy = 0;
    for (let k = 0; k < 3; k++) {
      const i = tri[3 * e + k], dx = g.nx[3 * e + k], dy = g.ny[3 * e + k];
      xx += u[i] * dx; yy += v[i] * dy; xy += 0.5 * (u[i] * dy + v[i] * dx);
    }
    exx[e] = xx; eyy[e] = yy; exy[e] = xy;
  }
}

// Nodal internal force from element stress: F = −∫ h σ · ∇N dA (N per node),
// with h the effective thickness (ice volume per unit area), as in the neXtSIM
// code; the momentum equation divides it by the node's lumped area (slab
// form, Ólason et al., 2026, Eqs. 1, 20, 21). Adds into fx, fy.
export function internalForce(tri, g, h, sxx, syy, sxy, fx, fy) {
  const ne = tri.length / 3;
  for (let e = 0; e < ne; e++) {
    const w = g.area[e] * h[e];
    if (!w || (!sxx[e] && !syy[e] && !sxy[e])) continue;
    for (let k = 0; k < 3; k++) {
      const i = tri[3 * e + k], dx = g.nx[3 * e + k], dy = g.ny[3 * e + k];
      fx[i] -= w * (sxx[e] * dx + sxy[e] * dy);
      fy[i] -= w * (sxy[e] * dx + syy[e] * dy);
    }
  }
}

// Neighbours of each node (nodes joined to it by an edge), as lists:
// node i's neighbours are list[start[i]] … list[start[i + 1] − 1].
export function nodeNeighbours(tri, nn) {
  const count = new Int32Array(nn + 1);
  for (let q = 0; q < tri.length; q++) count[tri[q] + 1] += 2;
  for (let i = 0; i < nn; i++) count[i + 1] += count[i];
  const all = new Int32Array(count[nn]), fill = count.slice(0, nn);
  for (let e = 0; e < tri.length; e += 3)
    for (let k = 0; k < 3; k++) {
      const i = tri[e + k];
      all[fill[i]++] = tri[e + (k + 1) % 3]; all[fill[i]++] = tri[e + (k + 2) % 3];
    }
  // each edge appears from both of its triangles: keep one of each
  const start = new Int32Array(nn + 1), list = new Int32Array(all.length);
  let n = 0;
  for (let i = 0; i < nn; i++) {
    start[i] = n;
    const seg = all.subarray(count[i], count[i + 1]).sort();
    for (let j = 0; j < seg.length; j++) if (j === 0 || seg[j] !== seg[j - 1]) list[n++] = seg[j];
  }
  start[nn] = n;
  return { start, list: list.subarray(0, n) };
}
