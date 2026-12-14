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

// Nodal internal force from element stress: F = -∫ hs σ · ∇N dA  (N per node),
// with hs the slab thickness h/c (Ólason et al., 2026, Eqs. 1, 20, 21).
// Adds into fx, fy.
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

// Lumped (diagonal) node quantities: sum over elements of value * area / 3.
export function lump(tri, area, value, out, floor = 0) {
  out.fill(0);
  const ne = tri.length / 3;
  for (let e = 0; e < ne; e++) {
    const w = Math.max(value[e], floor) * area[e] / 3;
    out[tri[3 * e]] += w; out[tri[3 * e + 1]] += w; out[tri[3 * e + 2]] += w;
  }
}
