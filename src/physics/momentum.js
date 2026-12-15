// Simplified sea-ice momentum equation, solved node by node:
//
//   m du/dt = A τ_air + A τ_water − m f k × u + F_internal
//
//   τ_air   = ρ_a C_a |U_a| U_a                     wind stress (uniform wind)
//   τ_water = ρ_w C_w |U_w − u| R(θ_w) (U_w − u)    water drag, ocean at rest (U_w = 0)
//   R(θ_w)  = [cos θ_w  −sin θ_w; sin θ_w  cos θ_w]  turns the drag by the ocean
//             turning angle θ_w, to the left in the northern hemisphere
//   f       = 2 Ω sin(latitude)                      Coriolis parameter
//   m       = ρ_i h × area,  A = c × area            (lumped onto nodes)
//   h: effective thickness (ice volume per unit area), c: concentration
//
// Forcing f: { windSpeed (m/s), windDir (° on the map, clockwise from up,
// blowing towards), Ca, Cw (drag coefficients), turn (θ_w, °; default 0) }.
// Default values in the app, and ρ_a, follow neXtSIM's operational 10 km
// configuration with ECMWF forcing: C_a = 2.125e-3, C_w = 6.1625e-3, θ_w = 20°.
//
// No sea-surface tilt, no landfast-ice grounding. Water drag and Coriolis are
// treated implicitly (drag linearised around the old velocity), so the update
// is stable for any time step; each node solves a 2 × 2 system. The turned
// drag enters that system as in neXtSIM (Ólason et al., 2026, Eqs. 24–30).

import { toLatLon } from '../geo/grid.js';

export const PHYSICS = {
  rhoIce: 917,        // kg/m³
  rhoAir: 1.22,       // kg/m³ (as in neXtSIM)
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
//
// With D = A ρ_w C_w |U_w − u| (old u), per node:
//   m (u' − u)/dt = A τ_air + D R(θ_w)(U_w − u') − m f k × u' + F
// i.e. [a  −b; b  a] [u'; v'] = [rx; ry] with a = m/dt + D cos θ_w,
// b = m f + D sin θ_w (θ_w taken with the sign of f).
export function solveVelocity(s, f, dt) {
  const { u, v, mass, iceArea, fx, fy, cor, fixed } = s;
  const [tax, tay] = windStress(f);
  const uwx = 0, uwy = 0;                      // ocean currents: zero for now
  const kw = PHYSICS.rhoWater * f.Cw;
  const turn = (f.turn ?? 0) * Math.PI / 180, ct = Math.cos(turn), st = Math.sin(turn);
  for (let i = 0; i < u.length; i++) {
    if (fixed[i]) { u[i] = 0; v[i] = 0; continue; }
    const m = mass[i], sn = cor[i] < 0 ? -st : st;
    const du = uwx - u[i], dv = uwy - v[i];
    const D = iceArea[i] * kw * Math.sqrt(du * du + dv * dv);
    const a = m / dt + D * ct, b = m * cor[i] + D * sn;
    const rx = m / dt * u[i] + iceArea[i] * tax + D * (uwx * ct - uwy * sn) + fx[i];
    const ry = m / dt * v[i] + iceArea[i] * tay + D * (uwy * ct + uwx * sn) + fy[i];
    const det = a * a + b * b;
    u[i] = (a * rx + b * ry) / det;
    v[i] = (a * ry - b * rx) / det;
  }
}
