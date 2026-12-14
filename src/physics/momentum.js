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

export function windStress(f) {
  const rad = f.windDir * Math.PI / 180;      // direction on the map, clockwise from up
  const ux = f.windSpeed * Math.sin(rad), uy = f.windSpeed * Math.cos(rad);
  const k = PHYSICS.rhoAir * f.Ca * f.windSpeed;
  return [k * ux, k * uy];                     // N/m²
}

// Update node velocities u, v in place. `fixed[i]` nodes are held at rest.
// mass (kg), iceArea (m²), fx, fy (N) are lumped node values.
export function solveVelocity(s, f, dt) {
  const { x, y, u, v, mass, iceArea, fx, fy, fixed } = s;
  const [tax, tay] = windStress(f);
  const uwx = 0, uwy = 0;                      // ocean currents: zero for now
  for (let i = 0; i < u.length; i++) {
    if (fixed[i]) { u[i] = 0; v[i] = 0; continue; }
    const m = mass[i];
    const lat = toLatLon(x[i], y[i])[0];
    const mf = m * 2 * PHYSICS.omega * Math.sin(lat * Math.PI / 180);
    const D = iceArea[i] * PHYSICS.rhoWater * f.Cw * Math.hypot(uwx - u[i], uwy - v[i]);
    const a = m / dt + D;
    const rx = m / dt * u[i] + iceArea[i] * tax + D * uwx + fx[i];
    const ry = m / dt * v[i] + iceArea[i] * tay + D * uwy + fy[i];
    // [a  -mf; mf  a] [u; v] = [rx; ry]
    const det = a * a + mf * mf;
    u[i] = (a * rx + mf * ry) / det;
    v[i] = (a * ry - mf * rx) / det;
  }
}
