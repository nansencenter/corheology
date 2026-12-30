// Threads for the sub-steps (model/pool.js, model/substep.js; nodal scheme: model/nodalsteps.js).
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
import { createNodalModel } from '../src/model/nodal.js';
import { createPool, createStore } from '../src/model/pool.js';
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

// --- nodal scheme: here the results do not depend on the number of threads at all ---

const nodal = (rheology = bbm, m = mesh, i = ice, opts) => createNodalModel(m, i, m.inside, rheology, { params: p, remesh: { minEdge: 0.6, maxEdge: 1.4 }, ...opts });
async function pool(threads) { const q = await createPool(threads); pools.push(q); assert.ok(q, 'pool started'); return q; }
// compact ice, 1 m thick, in a square with a coast on three sides, or on all: [mesh, ice]
function square(L, right) {
  const m = generateMesh({ rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', right, 'closed', 'closed'], sharp: true }] }, { h: 50e3 }), one = new Float64Array(m.tri.length / 3).fill(1);
  return [m, { c: one, h: one }];
}
const storm = k => ({ ...wind, windSpeed: 25, windDir: 60 * Math.floor(k / 4) });
// all that is stored, to the last bit
function same(a, b, what) {
  for (const k of ['x', 'y', 'u', 'v', 'us', 'vs', 'a', 'V']) assert.ok(a.state[k].length === b.state[k].length && a.state[k].every((q, i) => q === b.state[k][i]), `${what}: ${k}`);
  for (const [k, arr] of Object.entries(a.state.rstate)) assert.ok(arr.every((q, i) => q === b.state.rstate[k][i]), `${what}: ${k}`);
}

test('nodal scheme: the same results to the last bit, whatever the number of threads', async t => {
  const pools = { 1: null, 2: await pool(2), 3: await pool(3), 5: await pool(5) };
  const box = square(1000e3, 'open'), events = { inserted: 0, removed: 0, left: 0 };
  const widening = { ...p, gamma: 35 };
  for (const [name, create, steps, wind, params = p] of [['Arctic', () => nodal(), 16, storm], ['Arctic, γ = 35°', () => nodal(), 6, storm, widening], ['Arctic, damage at the edges, stress evened out', () => nodal(bbm, mesh, ice, { damageAt: 'edges', evenOut: 0.5 }), 6, storm], ['box, open on the right', () => nodal(bbm, ...box), 60, () => ({ ...storm(0), windDir: 80 })]]) {
    const one = create(), several = [2, 3, 5].map(threads => ({ threads, m: create() })), changing = create();
    for (const { m, threads } of several) m.setPool(pools[threads]);
    for (let k = 0; k < steps; k++) {
      one.step(900, wind(k), params);
      for (const { m, threads } of several) { m.step(900, wind(k), params); assert.equal(m.stats().threads, threads); }
      const threads = [1, 2, 5][k % 3];
      changing.setPool(pools[threads]);
      changing.step(900, wind(k), params);
      assert.equal(changing.stats().threads, threads);
    }
    for (const { m, threads } of several) same(one, m, `${name}, ${threads} threads`);
    same(one, changing, `${name}, the number of threads changes while the model runs`);
    const { renoding: r, exported, threads } = one.stats();
    assert.equal(threads, 1);
    events.inserted += r.inserted; events.removed += r.removed; events.left += exported.area / 1e6;
  }
  t.diagnostic(`${events.inserted} nodes added, ${events.removed} removed, ${events.left.toFixed(0)} km² of ice left`);
  assert.ok(events.inserted > 20 && events.removed > 20 && events.left > 1e4);
});

test('nodal scheme: one thread for little ice, for rheologies the helpers do not know, and without stress', async () => {
  const q = await pool(2), free = byId('freedrift');
  for (const [name, m] of [['little ice', nodal(bbm, ...square(200e3, 'closed'))], ['own rheology', nodal({ ...bbm, id: 'own-bbm' })], ['free drift', nodal(free)]]) {
    m.setPool(q);
    m.step(900, wind, p);
    assert.equal(m.stats().threads, 1, name);
  }
  const m = nodal(); m.setPool(q); m.step(900, wind, p);
  assert.equal(m.stats().threads, 2, 'BBM on the Arctic');
  m.setRheology(free, {}); m.step(900, wind, {});
  assert.equal(m.stats().threads, 1, 'after a change to free drift');
});

test('nodal scheme: after a thread has failed, the model goes on as if nothing had happened', async () => {
  const q = await pool(3), a = nodal(), b = nodal();
  b.setPool(q);
  for (const m of [a, b]) m.step(900, wind, p);
  assert.throws(() => b.step(900, wind, { ...p, lambda0: 1n }));   // BigInt × number: TypeError in every thread
  assert.ok(q.broken);
  for (const m of [a, b]) m.step(900, wind, p);
  assert.equal(b.stats().threads, 1);
  same(a, b, 'after the failure');
});

test('memory for the sub-steps: zeros, each array on its own, none at the same place of a page; used again', () => {
  const store = createStore();
  for (const share of [false, true]) for (const n of [1, 1000, 2048, 35266, 35266, 100]) {
    store.clear(share);
    const list = [...Array.from({ length: 11 }, () => store.take(Float64Array, n)), store.take(Uint8Array, n), store.take(Int32Array, n), store.take(Float64Array, 0)];
    list.forEach((a, k) => { assert.ok(a.length === (k < 13 ? n : 0) && a.every(v => v === 0) && a.buffer instanceof SharedArrayBuffer === share); a.fill(k + 1); });
    list.forEach((a, k) => assert.ok(a.every(v => v === k + 1), `array ${k} of ${n} numbers keeps its values`));
    const at = list.map(a => a.byteOffset % 16384).sort((a, b) => a - b);   // a page: 16 kB
    at.forEach((b, k) => assert.ok(k === 0 || b - at[k - 1] >= 1024, `${n} numbers: places ${at}`));
  }
  const take = () => { store.clear(true); return [store.take(Float64Array, 5000), store.take(Float64Array, 7000)]; };
  take();
  const [a, b] = take(), [c] = take();
  assert.ok(a.buffer === b.buffer && a.buffer === c.buffer && a.byteOffset === c.byteOffset, 'one block, kept for the next step');
});
