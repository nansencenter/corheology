// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { makeThickness } from '../src/geo/field.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh, CLOSED, meshStats } from '../src/mesh/generate.js';
import { remesh } from '../src/mesh/remesh.js';
import { initialIce } from '../src/model/init.js';
import { createModel } from '../src/model/model.js';
import { byId } from '../src/rheology/index.js';

const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
const h = 50e3;
const mesh = generateMesh(buildDomain(makeGrid(J('sic_19980315.json'))), { h });
const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
const fixed = Uint8Array.from(mesh.bnd, b => (b === CLOSED ? 1 : 0));

const totals = (x, y, tri, f) => {
  let s = 0;
  for (let e = 0; e < tri.length / 3; e++) {
    const [a, b, c] = [tri[3 * e], tri[3 * e + 1], tri[3 * e + 2]];
    s += f[e] * ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2;
  }
  return s;
};
const quality = m => meshStats({ ...m, edges: new Uint32Array(), edgeType: new Uint8Array() });

// distort the mesh: squeeze and stretch free nodes with a smooth displacement field
function distorted() {
  const x = Float64Array.from(mesh.x), y = Float64Array.from(mesh.y);
  for (let i = 0; i < x.length; i++) {
    if (fixed[i]) continue;
    const dx = 0.25 * h * Math.sin(x[i] / 400e3) * Math.cos(y[i] / 300e3);
    const dy = 0.25 * h * Math.cos(x[i] / 350e3);
    x[i] += dx; y[i] += dy;
  }
  return { x, y, u: new Float64Array(x.length), v: new Float64Array(x.length), fixed, tri: mesh.tri };
}

test('remeshing a distorted mesh improves it and conserves ice exactly', () => {
  const m = distorted();
  // the distortion must not turn any triangle inside out
  for (let e = 0; e < m.tri.length / 3; e++) {
    const [a, b, c] = [m.tri[3 * e], m.tri[3 * e + 1], m.tri[3 * e + 2]];
    assert.ok((m.x[b] - m.x[a]) * (m.y[c] - m.y[a]) - (m.x[c] - m.x[a]) * (m.y[b] - m.y[a]) > 0, `triangle ${e} inverted`);
  }
  const q0 = quality(m);
  const damage = new Float64Array(mesh.tri.length / 3).fill(0.3);   // intensive field
  const fields = { c: ice.c, h: ice.h, damage };
  const before = { c: totals(m.x, m.y, m.tri, ice.c), h: totals(m.x, m.y, m.tri, ice.h) };
  const r = remesh({ ...m, fields }, h);
  const q1 = quality(r);
  assert.ok(r.stats.collapses + r.stats.splits + r.stats.flips > 20, JSON.stringify(r.stats));
  assert.ok(q1.below30Pct < q0.below30Pct, `${q1.below30Pct} vs ${q0.below30Pct}`);
  assert.ok(q1.edgeMaxKm <= 1.8 * h / 1e3 + 1e-6);
  for (const k of ['c', 'h']) {
    const after = totals(r.x, r.y, r.tri, r.fields[k]);
    assert.ok(Math.abs(after - before[k]) < 1e-12 * before[k], `${k}: ${after} vs ${before[k]}`);
  }
  assert.ok(r.fields.damage.every(d => Math.abs(d - 0.3) < 1e-12), 'a constant field stays constant');
  assert.ok(r.fields.c.every(c => c >= 0 && c <= 1 + 1e-12));
});

test('remeshing never moves or removes land nodes', () => {
  const m = distorted();
  const r = remesh({ ...m, fields: { c: ice.c, h: ice.h } }, h);
  const land = new Set();
  for (let i = 0; i < m.x.length; i++) if (fixed[i]) land.add(`${m.x[i]},${m.y[i]}`);
  const kept = new Set();
  for (let i = 0; i < r.x.length; i++) if (r.fixed[i]) kept.add(`${r.x[i]},${r.y[i]}`);
  for (const p of land) assert.ok(kept.has(p), `land node ${p} lost`);
});

test('30 days of free drift with remeshing: healthy mesh, ice conserved', () => {
  for (const windDir of [0, 180]) {
    const model = createModel(mesh, ice, mesh.inside, byId('freedrift'));
    const v0 = model.stats().volume;
    for (let k = 0; k < 96 * 30; k++) model.step(900, { windSpeed: 10, windDir, Ca: 1.2e-3, Cw: 5.5e-3 }, {});
    const st = model.stats(), q = quality(model.state);
    assert.ok(Math.abs(st.volume + st.exported.volume - v0) < 1e-12 * v0, `wind ${windDir}: volume`);
    assert.ok(q.minAngle > 3, `wind ${windDir}: min angle ${q.minAngle}`);
    assert.ok(q.edgeMaxKm < 1.9 * h / 1e3, `wind ${windDir}: longest edge ${q.edgeMaxKm}`);
    assert.ok(st.remeshing.passes > 0);
  }
});
