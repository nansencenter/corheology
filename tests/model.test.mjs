// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { makeThickness } from '../src/geo/field.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh } from '../src/mesh/generate.js';
import { initialIce } from '../src/model/init.js';
import { createModel } from '../src/model/model.js';
import { PHYSICS } from '../src/physics/momentum.js';
import { byId, RHEOLOGIES } from '../src/rheology/index.js';

const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
const grid = makeGrid(J('sic_19980315.json'));
const sic = makeGrid(J('sic_20261101.json'));
const sit = makeThickness(J('sit_20261101.json'));
const mesh = generateMesh(buildDomain(grid), { h: 50e3 });
const ice = initialIce(mesh, sic, sit);
const wind = { windSpeed: 10, windDir: 0, Ca: 1.2e-3, Cw: 5.5e-3 };
const run = (forcing, steps, dt = 900) => {
  const m = createModel(mesh, ice, mesh.inside, byId('freedrift'));
  for (let k = 0; k < steps; k++) m.step(dt, forcing, {});
  return m;
};

test('initial ice is physical', () => {
  const { c, h } = ice;
  let iceElems = 0;
  for (let e = 0; e < c.length; e++) {
    assert.ok(c[e] >= 0 && c[e] <= 1);
    assert.ok(h[e] >= 0 && h[e] / Math.max(c[e], 1e-9) < 10);
    if (c[e] > 0) { iceElems++; assert.ok(h[e] > 0); }
  }
  assert.ok(iceElems > 0.4 * c.length);
});

test('thickness has no pole hole: triangles near 90°N get satellite thickness', () => {
  const { x, y, tri } = mesh;
  let n = 0;
  for (let e = 0; e < tri.length / 3; e++) {
    const [a, b, c] = [tri[3 * e], tri[3 * e + 1], tri[3 * e + 2]];
    const r = Math.hypot((x[a] + x[b] + x[c]) / 3, (y[a] + y[b] + y[c]) / 3);
    if (r > 150e3 || !ice.c[e]) continue;
    n++;
    assert.ok(ice.h[e] / ice.c[e] > 1, `triangle ${e}, ${(r / 1e3).toFixed(0)} km from the pole: ${ice.h[e] / ice.c[e]} m`);
  }
  assert.ok(n > 5);
});

test('free drift: speed and turning angle match the analytic steady state', () => {
  const m = run(wind, 96);
  // steady state, far from coasts, ignoring Coriolis: |u| = sqrt(ρa Ca / (ρw Cw)) |Ua|
  const expected = Math.sqrt(PHYSICS.rhoAir * wind.Ca / (PHYSICS.rhoWater * wind.Cw)) * wind.windSpeed;
  const { u, v, fixed } = m.state;
  let su = 0, sv = 0, n = 0, vmax = 0;
  for (let i = 0; i < u.length; i++) if (!fixed[i]) { su += u[i]; sv += v[i]; n++; vmax = Math.max(vmax, Math.hypot(u[i], v[i])); }
  assert.ok(Math.abs(vmax - expected) < 0.05 * expected, `max speed ${vmax} vs ${expected}`);
  const angle = Math.atan2(su / n, sv / n) * 180 / Math.PI; // clockwise from the wind (up)
  assert.ok(angle > 2 && angle < 20, `drift turned ${angle}° (should be right of the wind)`);
});

test('ice volume is conserved while nothing leaves the domain', () => {
  const m = run(wind, 200);
  const st = m.stats(), v0 = createModel(mesh, ice, mesh.inside, byId('freedrift')).stats().volume;
  assert.ok(Math.abs(st.volume + st.exported.volume - v0) < 1e-9 * v0);
  assert.ok(st.hmax > 3, 'ice piles up against the coast');
});

test('ice leaves through the open boundary and is removed', () => {
  const m = run({ ...wind, windSpeed: 20, windDir: 180 }, 96 * 15, 1800);
  const st = m.stats(), v0 = createModel(mesh, ice, mesh.inside, byId('freedrift')).stats().volume;
  assert.ok(st.exported.volume > 0, 'some ice exported');
  assert.ok(Math.abs(st.volume + st.exported.volume - v0) < 1e-9 * v0, 'volume + exported is conserved');
  assert.ok(m.state.tri.length < mesh.tri.length, 'triangles were removed');
});

test('closed-boundary nodes do not move; no triangle is inverted', () => {
  const m = run(wind, 200);
  const { x, y, tri, fixed } = m.state;
  for (let i = 0; i < x.length; i++) if (fixed[i]) assert.equal(m.state.u[i], 0);
  for (let k = 0; k < tri.length; k += 3) {
    const [a, b, c] = [tri[k], tri[k + 1], tri[k + 2]];
    assert.ok((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a]) > 0);
  }
});

test('every registered rheology follows the interface', () => {
  for (const r of RHEOLOGIES) {
    assert.ok(r.id && r.name && typeof r.stress === 'function' && typeof r.createState === 'function');
    for (const [k, d] of Object.entries(r.params)) assert.ok('value' in d && d.label, `${r.id}.${k}`);
  }
});
