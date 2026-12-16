// Threads for the sub-steps (model/pool.js, model/substep.js).
// Run with: node --test tests/
import { test, after } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { makeThickness } from '../src/geo/field.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh } from '../src/mesh/generate.js';
import { initialIce } from '../src/model/init.js';
import { createModel } from '../src/model/model.js';
import { createPool } from '../src/model/pool.js';
import { byId, paramValues } from '../src/rheology/index.js';

const J = f => JSON.parse(readFileSync(new URL('../data/' + f, import.meta.url)));
const mesh = generateMesh(buildDomain(makeGrid(J('sic_19980315.json'))), { h: 50e3 });
const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
const wind = { windSpeed: 10, windDir: 0, Ca: 1.2e-3, Cw: 5.5e-3 };
const bbm = byId('bbm'), p = paramValues(bbm);
const pools = [];
after(() => pools.forEach(q => q?.close()));

async function run(threads, steps = 8, rheology = bbm) {
  const m = createModel(mesh, ice, mesh.inside, rheology, { params: p, remeshOn: false });
  if (threads > 1) { const q = await createPool(threads); pools.push(q); assert.ok(q, 'pool started'); m.setPool(q); }
  for (let k = 0; k < steps; k++) m.step(900, wind, p);
  return m;
}
const diff = (a, b) => {
  let d = 0, s = 0;
  for (let i = 0; i < a.length; i++) { d = Math.max(d, Math.abs(a[i] - b[i])); s = Math.max(s, Math.abs(a[i])); }
  return d / s;
};

// BBM amplifies rounding differences (regime switches, damage thresholds):
// a serial run perturbed by 1e-12 drifts apart node by node within a few
// hours just as much. So: one step is compared node by node, longer runs by
// their totals.
test('BBM on 3 threads: same result as on one, up to rounding', async () => {
  const a = await run(1, 1), b = await run(3, 1);
  assert.equal(b.stats().threads, 3);
  assert.equal(a.stats().threads, 1);
  for (const [x, y] of [[a.state.u, b.state.u], [a.state.v, b.state.v],
    [a.state.rstate.sxx, b.state.rstate.sxx], [a.state.rstate.sxy, b.state.rstate.sxy]])
    assert.ok(diff(x, y) < 1e-8, `differs by ${diff(x, y)}`);    // grows with the sub-steps (200)
  const c = await run(1, 12), d = await run(3, 12);
  const sc = c.stats(), sd = d.stats(), mean = a => a.reduce((s, x) => s + x, 0) / a.length;
  for (const k of ['area', 'volume', 'vmean']) assert.ok(Math.abs(sc[k] - sd[k]) < 1e-4 * sc[k], k);
  assert.ok(Math.abs(mean(c.state.rstate.d) - mean(d.state.rstate.d)) < 1e-3 * mean(c.state.rstate.d), 'mean damage');
});

test('for a given number of threads, results are reproducible', async () => {
  const a = await run(4), b = await run(4);
  assert.deepEqual(Array.from(a.state.u), Array.from(b.state.u));
  assert.deepEqual(Array.from(a.state.rstate.d), Array.from(b.state.rstate.d));
});

test('rheologies the helpers do not know run on one thread', async () => {
  const own = { ...bbm, id: 'own-bbm' };
  const m = await run(2, 2, own);
  assert.equal(m.stats().threads, 1);
});

test('a failing thread stops the step with an error, not a hang', async () => {
  const q = await createPool(2); pools.push(q);
  const m = createModel(mesh, ice, mesh.inside, bbm, { params: p, remeshOn: false });
  m.setPool(q);
  assert.throws(() => m.step(900, wind, { ...p, lambda0: 1n }));   // BigInt × number: TypeError in every thread
  assert.ok(q.broken);
  m.step(900, wind, p);                      // and the model goes on, on one thread
  assert.equal(m.stats().threads, 1);
});
