// Momentum equation at a node (physics/momentum.js).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { solveVelocity, windStress, PHYSICS } from '../src/physics/momentum.js';

// one node of 1 m ice on 1 km², no internal force; run to steady state
function drift(forcing, cor = 0) {
  const F = v => Float64Array.of(v);
  const s = { u: F(0), v: F(0), mass: F(PHYSICS.rhoIce * 1e6), iceArea: F(1e6),
    fx: F(0), fy: F(0), cor: F(cor), fixed: Uint8Array.of(0) };
  for (let k = 0; k < 2000; k++) solveVelocity(s, forcing, 600);
  return [s.u[0], s.v[0]];
}
const wind = { windSpeed: 10, windDir: 0, Ca: 2.125e-3, Cw: 6.1625e-3 };
const deg = ([u, v]) => Math.atan2(u, v) * 180 / Math.PI;     // clockwise from up on the map

test('free drift without Coriolis: |u| = √(|τa| / (ρw Cw)), along the wind', () => {
  const [tx, ty] = windStress(wind), speed = Math.sqrt(Math.hypot(tx, ty) / (PHYSICS.rhoWater * wind.Cw));
  const u = drift(wind);
  assert.ok(Math.abs(Math.hypot(...u) - speed) < 1e-9 * speed);
  assert.ok(Math.abs(deg(u)) < 1e-9);
});

test('ocean turning angle: the drift turns by θw to the right (northern hemisphere)', () => {
  const [tx, ty] = windStress(wind), speed = Math.sqrt(Math.hypot(tx, ty) / (PHYSICS.rhoWater * wind.Cw));
  const u = drift({ ...wind, turn: 20 });
  assert.ok(Math.abs(Math.hypot(...u) - speed) < 1e-9 * speed, 'same speed');
  assert.ok(Math.abs(deg(u) - 20) < 1e-6, `turned by ${deg(u)}°`);
  // southern hemisphere (f < 0): to the left
  const s = drift({ ...wind, turn: 20 }, -1e-30);
  assert.ok(Math.abs(deg(s) + 20) < 1e-6, `turned by ${deg(s)}°`);
});

test('Coriolis turns the drift further to the right; the angle adds up with θw', () => {
  const f = 1.4e-4;
  const a = deg(drift(wind, f)), b = deg(drift({ ...wind, turn: 20 }, f));
  assert.ok(a > 0, `Coriolis alone: ${a}°`);
  assert.ok(b > a + 10, `with θw: ${b}° vs ${a}°`);
});
