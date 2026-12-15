// Momentum equation at a node (physics/momentum.js).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { solveVelocity, windStress, fillOpenWater, PHYSICS, MIN_SLAB } from '../src/physics/momentum.js';
import { nodeNeighbours } from '../src/numerics/fem.js';

// one node of 1 m slab ice, lumped area 1 km², no internal force; run to steady state
function drift(forcing, cor = 0) {
  const F = v => Float64Array.of(v);
  const s = { u: F(0), v: F(0), mass: F(PHYSICS.rhoIce * 1), rarea: F(1e-6),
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

test('slab form: the internal force acts per unit lumped area; mass has a floor; open water is skipped', () => {
  const F = a => Float64Array.from(a), dt = 10;
  const s = { u: F([0, 0, 0.3]), v: F([0, 0, 0]), mass: F([917, 1, 0]), rarea: F([1e-6, 1e-6, 1e-6]),
    fx: F([1e6, 1e6, 1e6]), fy: F([0, 0, 0]), cor: F([0, 0, 0]), fixed: Uint8Array.of(0, 0, 0) };
  solveVelocity(s, { windSpeed: 0, windDir: 0, Ca: 0, Cw: 0 }, dt);
  assert.ok(Math.abs(s.u[0] - dt * 1 / 917) < 1e-15, 'du = dt F/(A_n m)');
  assert.ok(Math.abs(s.u[1] - dt / (PHYSICS.rhoIce * MIN_SLAB)) < 1e-12, 'mass floor ρ_i × 5 cm');
  assert.equal(s.u[2], 0.3, 'open-water node left alone');
});

test('open-water velocities are smoothed out from the ice, as far as the number of passes', () => {
  // a strip of triangles: nodes 0..9 along y = 0 and 10..19 along y = 1; ice at nodes 0 and 10
  const tri = [];
  for (let i = 0; i < 9; i++) tri.push(i, i + 1, i + 10, i + 1, i + 11, i + 10);
  const nb = nodeNeighbours(Uint32Array.from(tri), 20);
  assert.deepEqual([...nb.list.subarray(nb.start[0], nb.start[1])], [1, 10]);
  assert.deepEqual([...nb.list.subarray(nb.start[5], nb.start[6])], [4, 6, 14, 15]);
  const u = new Float64Array(20), v = new Float64Array(20), mass = new Float64Array(20), fixed = new Uint8Array(20);
  u[0] = u[10] = 1; v[0] = v[10] = -2; mass[0] = mass[10] = 900;
  fillOpenWater(u, v, mass, fixed, nb, 3, new Float64Array(40));
  assert.ok(u[1] > 0 && u[3] > 0 && u[3] < u[1], 'decays away from the ice');
  assert.equal(u[4], 0, 'beyond 3 passes: at rest');
  assert.ok(Math.abs(v[1] / u[1] + 2) < 1e-12, 'same direction as the ice');
  assert.equal(u[0], 1, 'ice nodes unchanged');
});
