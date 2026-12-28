// Sea-ice momentum equation in neXtSIM's slab form (Ólason et al., 2026,
// Eqs. 1, 24–30, as in the neXtSIM code), solved node by node, per unit area:
//
//   m du/dt = τ_air + τ_water − m f k × u + (1/A_n) F_internal
//
//   τ_air   = ρ_a C_a |U_a| U_a                     wind stress (uniform wind)
//   τ_water = ρ_w C_w |U_w − u| R(θ_w) (U_w − u)    water drag, ocean at rest (U_w = 0)
//   R(θ_w)  = [cos θ_w  −sin θ_w; sin θ_w  cos θ_w]  turns the drag by the ocean
//             turning angle θ_w, to the left in the northern hemisphere
//   f       = 2 Ω sin(latitude)                      Coriolis parameter
//   m       slab mass per unit area at the node: the area-weighted mean of
//           ρ_i h/c over the surrounding triangles (0 for open water), at least
//           ρ_i MIN_SLAB
//   F_internal = −∫ h σ·∇N dA   (h effective thickness; see numerics/fem.js)
//   A_n     lumped area of the node: a third of the surrounding triangles' area
//
// The drag is not multiplied by the concentration: the slab moves as a whole,
// so free drift does not depend on concentration. Nodes with no ice around
// (m = 0) are not solved; their velocities are filled in from the ice after
// the sub-steps (fillOpenWater), so that the mesh moves smoothly there.
//
// Forcing f: { windSpeed (m/s), windDir (° on the map, clockwise from up,
// blowing towards), Ca, Cw (drag coefficients), turn (θ_w, °; default 0) }.
// Default values in the app, and ρ_a, follow neXtSIM's operational 10 km
// configuration with ECMWF forcing: C_a = 2.125e-3, C_w = 6.1625e-3, θ_w = 20°.
//
// No sea-surface tilt, no landfast-ice grounding. Water drag and Coriolis are
// treated implicitly (drag linearised around the old velocity), so the update
// is stable for any time step; each node solves a 2 × 2 system, as in neXtSIM.

import { toLatLon } from '../geo/grid.js';

export const PHYSICS = {
  rhoIce: 917,        // kg/m³
  rhoAir: 1.22,       // kg/m³ (as in neXtSIM)
  rhoWater: 1025,     // kg/m³
  omega: 7.2921e-5,   // 1/s, Earth's rotation rate
};

// Smallest slab thickness for the node mass, m (neXtSIM's dynamics.min_h)
export const MIN_SLAB = 0.05;

export function windStress(f) {
  const rad = f.windDir * Math.PI / 180;      // direction on the map, clockwise from up
  const ux = f.windSpeed * Math.sin(rad), uy = f.windSpeed * Math.cos(rad);
  const k = PHYSICS.rhoAir * f.Ca * f.windSpeed;
  return [k * ux, k * uy];                     // N/m²
}

// Coriolis parameter f = 2 Ω sin(latitude) at each node, 1/s, into `out`.
// Computed once per time step: nodes move less than a km per step.
export function coriolis(x, y, out) {
  for (let i = 0; i < x.length; i++)
    out[i] = 2 * PHYSICS.omega * Math.sin(toLatLon(x[i], y[i])[0] * Math.PI / 180);
}

// Update node velocities u, v in place over one (sub-)step dt.
// Per node: mass (slab mass per unit area, kg/m², 0 for open water), rarea
// (1/A_n, 1/m²), fx, fy (internal force, N), cor (Coriolis parameter, see
// coriolis), fixed (held at rest). Open-water nodes are left as they are.
//
// With D = ρ_w C_w |U_w − u| (old u), per node:
//   m (u' − u)/dt = τ_air + D R(θ_w)(U_w − u') − m f k × u' + F / A_n
// i.e. [a  −b; b  a] [u'; v'] = [rx; ry] with a = m/dt + D cos θ_w,
// b = m f + D sin θ_w (θ_w taken with the sign of f).
//
// s.newDrag: D from the new velocity u' instead of the old one, solved exactly
// (dragSpeed). For long steps without sub-steps: there is no old drag on ice that
// starts from rest, so in one long step thin ice would become far too fast.
export function solveVelocity(s, f, dt) {
  const { u, v, mass, rarea, fx, fy, cor, fixed, newDrag = false } = s;
  const [tax, tay] = windStress(f);
  const uwx = 0, uwy = 0;                      // ocean currents: zero for now
  const kw = PHYSICS.rhoWater * f.Cw, mMin = PHYSICS.rhoIce * MIN_SLAB;
  const turn = (f.turn ?? 0) * Math.PI / 180, ct = Math.cos(turn), st = Math.sin(turn);
  for (let i = 0; i < u.length; i++) {
    if (fixed[i]) { u[i] = 0; v[i] = 0; continue; }
    if (mass[i] === 0) continue;               // open water
    const m = Math.max(mass[i], mMin), sn = cor[i] < 0 ? -st : st;
    const du = uwx - u[i], dv = uwy - v[i];
    let D = kw * Math.sqrt(du * du + dv * dv);
    if (newDrag) {
      const px = tax + fx[i] * rarea[i] - m / dt * du + m * cor[i] * uwy;
      const py = tay + fy[i] * rarea[i] - m / dt * dv - m * cor[i] * uwx;
      D = kw * dragSpeed(Math.sqrt(px * px + py * py), m / dt, m * cor[i], kw * ct, kw * sn);
    }
    const a = m / dt + D * ct, b = m * cor[i] + D * sn;
    const rx = m / dt * u[i] + tax + D * (uwx * ct - uwy * sn) + fx[i] * rarea[i];
    const ry = m / dt * v[i] + tay + D * (uwy * ct + uwx * sn) + fy[i] * rarea[i];
    const det = a * a + b * b;
    u[i] = (a * rx + b * ry) / det;
    v[i] = (a * ry - b * rx) / det;
  }
}

// Speed w of the ice relative to the water at the end of a step: the equation
// above, written for u' − U_w, gives
//   w |(p + a w, q + b w)| = r
// with r the size of all terms that do not depend on it, p = m/dt, q = m f,
// a = ρ_w C_w cos θ_w and b = ρ_w C_w sin θ_w. The left side grows with w, so
// Newton's method finds the only solution, coming from above.
function dragSpeed(r, p, q, a, b) {
  if (!(r > 0)) return 0;
  let w = Math.min(r / Math.hypot(p, q), a || b ? Math.sqrt(r / Math.hypot(a, b)) : Infinity);
  for (let k = 0; k < 20; k++) {
    const A = p + a * w, B = q + b * w, S = A * A + B * B;
    const d = (w * w * S - r * r) / (2 * w * (S + w * (a * A + b * B)));
    w -= d;
    if (!(d > 1e-12 * w)) break;
  }
  return w;
}

// Velocities of open-water nodes (mass 0, not fixed) from the ice around
// them, as in neXtSIM: `passes` rounds in which each such node takes the mean
// velocity of its neighbours (nb from numerics/fem.js nodeNeighbours). After
// n passes the velocities reach about n nodes into the open water; further
// out the nodes stay at rest. tmp: scratch, Float64Array(2 × number of nodes).
export function fillOpenWater(u, v, mass, fixed, nb, passes, tmp) {
  const { start, list } = nb, open = [];
  for (let i = 0; i < u.length; i++) if (mass[i] === 0 && !fixed[i]) open.push(i);
  for (let it = 0; it < passes && open.length; it++) {
    for (let q = 0; q < open.length; q++) {
      const i = open[q], j0 = start[i], j1 = start[i + 1];
      let su = 0, sv = 0;
      for (let j = j0; j < j1; j++) { su += u[list[j]]; sv += v[list[j]]; }
      const n = j1 - j0 || 1;
      tmp[2 * q] = su / n; tmp[2 * q + 1] = sv / n;
    }
    for (let q = 0; q < open.length; q++) { u[open[q]] = tmp[2 * q]; v[open[q]] = tmp[2 * q + 1]; }
  }
}
