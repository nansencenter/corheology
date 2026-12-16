// Idealised funnel setup (src/geo/idealized.js). Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { buildFunnel, funnelIce } from '../src/geo/idealized.js';
import { generateMesh, CLOSED } from '../src/mesh/generate.js';
import { createModel } from '../src/model/model.js';
import { byId, paramValues } from '../src/rheology/index.js';

test('funnel: area, initial ice area and boundary lengths', () => {
  const d = buildFunnel();                   // 400 km top, 500 km high, nose 100 × 100 km
  assert.equal(d.stats.areaKm2, (400 + 100) / 2 * 400 + 100 * 100);
  assert.ok(Math.abs(d.stats.iceAreaKm2 - 100000) < 1e-6);
  assert.equal(d.stats.openKm, 500);         // top 400 km + nose end 100 km
  assert.ok(Math.abs(d.stats.closedKm - (2 * Math.hypot(150, 400) + 2 * 100)) < 1e-9);
  assert.throws(() => buildFunnel({ noseWidth: 500e3 }));
});

test('funnel mesh keeps the corners; walls closed, top and nose end open', () => {
  const d = buildFunnel(), mesh = generateMesh(d, { h: 10e3 });
  for (const [cx, cy] of d.rings[0].pts)
    assert.ok(mesh.x.some((x, i) => Math.hypot(x - cx, mesh.y[i] - cy) < 1), `corner ${cx / 1e3}, ${cy / 1e3} km`);
  for (let i = 0; i < mesh.x.length; i++) {
    if (!mesh.bnd[i]) continue;
    const top = Math.abs(mesh.y[i] - 250e3) < 1, end = Math.abs(mesh.y[i] + 250e3) < 1;
    const corner = Math.abs(Math.abs(mesh.x[i]) - (top ? 200e3 : 50e3)) < 1;
    if ((top || end) && !corner) assert.notEqual(mesh.bnd[i], CLOSED, 'open edge');
    if (!top && !end) assert.equal(mesh.bnd[i], CLOSED, 'wall');
  }
  assert.ok(mesh.stats.minAngle > 20);
});

test('funnel ice: 100 %, 1 m, down to the nose; BBM pushes it out through the nose, conserving ice', () => {
  const d = buildFunnel(), mesh = generateMesh(d, { h: 10e3 }), ice = funnelIce(mesh, d);
  const p = paramValues(byId('bbm'));
  const m = createModel(mesh, ice, mesh.inside, byId('bbm'), { params: p, h: 10e3 });
  const v0 = m.stats().volume;
  assert.ok(Math.abs(v0 - 100e9) < 0.01 * 100e9, `initial volume ${v0 / 1e9} km³`);
  for (let e = 0; e < ice.c.length; e++) assert.ok(ice.c[e] === 0 || (ice.c[e] === 1 && ice.h[e] === 1));
  const wind = { windSpeed: 20, windDir: 180, Ca: 2.125e-3, Cw: 6.1625e-3, turn: 20 };
  for (let k = 0; k < 4 * 96; k++) m.step(900, wind, p);
  const s = m.stats();
  assert.ok(s.exported.volume > 0.5e9, `left through the nose: ${s.exported.volume / 1e9} km³`);
  assert.ok(Math.abs(s.volume + s.exported.volume - v0) < 1e-9 * v0, 'ice conserved');
  assert.ok(s.vmax < 1, `max speed ${s.vmax} m/s`);
});
