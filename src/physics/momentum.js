// Simplified sea-ice momentum equation, solved node by node:
//
//   m du/dt = A τ_air + A τ_water − m f k × u + F_internal
//
//   τ_air   = ρ_a C_a |U_a| U_a                     wind stress (uniform wind)
//   τ_water = ρ_w C_w |U_w − u| (U_w − u)           water drag, ocean at rest (U_w = 0)
//   f       = 2 Ω sin(latitude)                      Coriolis parameter
//   m       = ρ_i h × area,  A = c × area            (lumped onto nodes)
//   h: effective thickness (ice volume per unit area), c: concentration
//
// No sea-surface tilt, no landfast-ice grounding. Water drag and Coriolis are
// treated implicitly (drag linearised around the old velocity), so the update
// is stable for any time step; each node solves a 2 × 2 system.

import { toLatLon } from '../geo/grid.js';

export const PHYSICS = {
  rhoIce: 917,        // kg/m³
  rhoAir: 1.3,        // kg/m³
  rhoWater: 1025,     // kg/m³
  omega: 7.2921e-5,   // 1/s, Earth's rotation rate
};

// Floors for the lumped node mass and ice area: open-water triangles still
// carry a little mass so they move along and feel some drag; their ice stays zero.
export const H_FLOOR = 0.01;   // m, effective thickness used for mass
export const C_FLOOR = 0.01;   // concentration used for drag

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
// `fixed[i]` nodes are held at rest. mass (kg), iceArea (m²), fx, fy (N) are
// lumped node values; cor is the Coriolis parameter per node (see coriolis).
export function solveVelocity(s, f, dt) {
  const { u, v, mass, iceArea, fx, fy, cor, fixed } = s;
  const [tax, tay] = windStress(f);
  const uwx = 0, uwy = 0;                      // ocean currents: zero for now
  const kw = PHYSICS.rhoWater * f.Cw;
  for (let i = 0; i < u.length; i++) {
    if (fixed[i]) { u[i] = 0; v[i] = 0; continue; }
    const m = mass[i], mf = m * cor[i];
    const du = uwx - u[i], dv = uwy - v[i];
    const D = iceArea[i] * kw * Math.sqrt(du * du + dv * dv);
    const a = m / dt + D;
    const rx = m / dt * u[i] + iceArea[i] * tax + D * uwx + fx[i];
    const ry = m / dt * v[i] + iceArea[i] * tay + D * uwy + fy[i];
    // [a  -mf; mf  a] [u; v] = [rx; ry]
    const det = a * a + mf * mf;
    u[i] = (a * rx + mf * ry) / det;
    v[i] = (a * ry - mf * rx) / det;
  }
}
