// Two options of the nodal scheme (src/model/nodal.js): damage at the edges instead of in the cells (damageAt),
// and broken ice that evens out its stress between neighbouring edges (evenOut).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { makeThickness } from '../src/geo/field.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh, OPEN } from '../src/mesh/generate.js';
import { initialIce } from '../src/model/init.js';
import { createNodalModel } from '../src/model/nodal.js';
import { edgeOperator, edgeMean, cellMean, evenOutStress } from '../src/numerics/edges.js';
import { byId, paramValues } from '../src/rheology/index.js';

const bbm = byId('bbm'), p = paramValues(bbm), h = 20e3, L = 20 * h, dt = 900;
const wind = (windSpeed, windDir) => ({ windSpeed, windDir, Ca: 2.125e-3, Cw: 6.1625e-3, turn: 20 });
const zeros = n => new Float64Array(n), mean = a => a.reduce((s, v) => s + v, 0) / a.length;
// a square of compact ice, 1 m thick, with a coast all around; or open water on the right
function box(right, rheology, opts) {
  const mesh = generateMesh({ rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', right, 'closed', 'closed'], sharp: true }] }, { h }), one = zeros(mesh.tri.length / 3).fill(1);
  return createNodalModel(mesh, { c: one, h: one }, mesh.inside, rheology, { h, params: p, ...opts });
}
// the edges of the ice in the model m as it is now
function edgesOf({ state: { x, y, a, h, mesh }, outline: { no, type } }) {
  return edgeOperator(x, y, mesh, no, Uint8Array.from(x, (_, i) => (i < no ? type[i] === OPEN : a[i] === 0)), h);
}
const close = (a, b, most, what) => a.forEach((v, i) => assert.ok(Math.abs(v - b[i]) <= 1e-6 * most, `${what}, ${i}: ${v}, ${b[i]} expected`));   // on the map: 7 digits

test('the option decides where the damage is; the map gets the values of the edges; the stress evens out within the given time', () => {
  // ice at rest; in the first step, the rheology writes some stress and damage, and then leaves them alone
  const value = [k => 3e4 * Math.sin(k), k => 2e4 * Math.cos(2 * k), k => 1e4 * Math.sin(3 * k), k => 0.5 + 0.49 * Math.sin(5 * k)], names = ['sxx', 'syy', 'sxy', 'd'];
  for (const damageAt of [undefined, 'cells', 'edges']) {
    let next = 0, on = true;
    const calls = new Set(), write = ({ ne, state }) => { if (on) for (let e = 0; e < ne; e++, next++) names.forEach((name, k) => { if (state[name]) state[name][e] = value[k](next); }); };
    const m = box('open', {
      createState: n => Object.fromEntries(names.map(name => [name, zeros(n)])), ice: {},
      stress(ctx) { calls.add('stress'); write(ctx); },
      edgeStress(ctx) { calls.add('edgeStress'); write(ctx); },
      cellDamage({ ne, keep, state: { d } }) { calls.add('cellDamage'); keep.fill(1); if (on) for (let i = 0; i < ne; i++) d[i] = value[3](i); },
    }, { damageAt, flow: () => [0, 0] });
    const s = m.state, op = edgesOf(m), n = op.volume.length, S = value.slice(0, 3).map(f => zeros(n).map((_, e) => f(e)));
    const atEdges = damageAt === 'edges', cells = a => { const A = zeros(s.x.length); cellMean(op, a, A); return A; };
    m.step(dt, null, {});
    on = false;
    assert.deepEqual([...calls], atEdges ? ['stress'] : ['edgeStress', 'cellDamage']);
    const d = atEdges ? zeros(n).map((_, e) => value[3](e)) : edgeMean(op, s.rstate.d, zeros(n));
    for (const [step, evenOut] of [[1, 0], [2, 2], [3, 0.5]]) {
      if (evenOut) { m.setOptions({ evenOut }); m.step(dt, null, {}); evenOutStress(op, d, S, 1 - Math.exp(-dt / (3600 * evenOut))); }
      S.forEach((a, k) => close(s.rstate[names[k]], cells(a), 3e-2, `step ${step}, ${names[k]} of the cells`));   // to rounding
      const F = m.fields();
      assert.equal(F.d.length, s.x.length);
      if (!atEdges) { assert.equal(F.edges, undefined); continue; }
      assert.deepEqual(F.edges.node, op.node);
      close(F.edges.d, d, 1, 'damage'); close(F.d, cells(d), 1, 'mean damage');
      close(F.edges.sN, S[0].map((v, e) => (v + S[1][e]) / 2), 3e4, 'normal stress');
      close(F.edges.tau, S[0].map((v, e) => Math.hypot((v - S[1][e]) / 2, S[2][e])), 3e4, 'shear stress');
      for (const k of ['div', 'shear']) assert.ok(F.edges[k].length === n && F.edges[k].every(v => v === 0), k);
    }
  }
});

test('the damage can change its place while the model runs: it goes on from the mean of the two cells, or of the edges of a cell', t => {
  const m = box('open', bbm), s = m.state, s0 = m.stats(), go = k => { for (; k > 0; k--) m.step(dt, wind(20, 90), p); };
  const damage = () => mean(Array.from(s.rstate.d).filter((_, i) => s.a[i] > 0)), seen = [];
  go(60);
  for (const damageAt of ['edges', 'cells', 'edges']) {
    const before = damage();
    m.setOptions({ damageAt, evenOut: damageAt === 'edges' ? 0.5 : 0 });
    const F = m.fields(), op = edgesOf(m);
    assert.equal(!!F.edges, damageAt === 'edges');
    if (F.edges) close(F.edges.d, edgeMean(op, s.rstate.d, zeros(op.volume.length)), 1, 'damage of an edge');
    go(1);
    seen.push(`${before.toFixed(3)} → ${damage().toFixed(3)}`);
    assert.ok(before > 0.2 && Math.abs(damage() - before) < 0.03, `mean damage ${seen.at(-1)}`);
    go(30);
  }
  t.diagnostic(`mean damage before and after the first step at the edges, in the cells, and at the edges again: ${seen.join(', ')}`);
  const e = m.stats();
  assert.ok(Math.abs((e.volume + e.exported.volume) / s0.volume - 1) < 1e-12 && e.exported.volume > 0.005 * s0.volume && s.rstate.d.every(d => d >= 0 && d < 1));
});

test('with damage at the edges, ice still holds in a closed box against a wind of 10 m/s', t => {
  for (const evenOut of [0, 0.5]) {
    const m = box('closed', bbm, { damageAt: 'edges', evenOut }), s0 = m.stats();
    for (let k = 0; k < 96; k++) m.step(dt, wind(10, 0), p);
    const s = m.stats(), lost = 1 - s.area / s0.area, broken = mean(m.fields().edges.d.map(d => (d > 0.5 ? 1 : 0)));
    t.diagnostic(`evenOut ${evenOut} h: ${(100 * lost).toFixed(3)} % of the ice ridged, mean speed ${(1e3 * s.vmean).toFixed(2)} mm/s, damage above 0.5 at ${(100 * broken).toFixed(0)} % of the edges`);
    assert.ok(broken > 0.2 && lost < 3e-3 && s.vmean < 1e-3, `${lost} ridged, ${s.vmean} m/s`);   // 3 % if nodes can zigzag freely
  }
});

// Difference between an edge and the mean of the four other edges of its two triangles, root mean square, where all five are broken
function noise({ node, d }, a) {
  const n = node.length / 4, key = (i, j) => `${Math.min(i, j)} ${Math.max(i, j)}`, at = new Map(Array.from({ length: n }, (_, e) => [key(node[4 * e], node[4 * e + 1]), e]));
  let sum = 0, count = 0;
  for (let e = 0; e < n; e++) {
    const [i, j, k, l] = node.subarray(4 * e, 4 * e + 4), near = l < 0 ? [] : [[i, k], [j, k], [i, l], [j, l]].map(([p, q]) => at.get(key(p, q)));
    if (near.length < 4 || ![e, ...near].every(f => d[f] > 0.5)) continue;
    sum += (a[e] - mean(near.map(f => a[f]))) ** 2; count++;
  }
  return Math.sqrt(sum / count);
}

test('BBM on the Arctic: with damage at the edges, drift, damage and ridging stay within 10 %; the evening out takes half of the noise off the stress', t => {
  const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
  const mesh = generateMesh(buildDomain(makeGrid(J('sic_19980315.json'))), { h: 50e3 });
  const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
  const [cells, edges, even] = [{}, { damageAt: 'edges' }, { damageAt: 'edges', evenOut: 0.5 }].map(opts => {
    const m = createNodalModel(mesh, ice, mesh.inside, bbm, { h: 50e3, params: p, ...opts }), s0 = m.stats();
    for (let k = 0; k < 72; k++) m.step(dt, wind(10, 180), p);
    const s = m.stats(), { edges: e } = m.fields(), { c, rstate } = m.state;
    assert.ok(Math.abs((s.volume + s.exported.volume) / s0.volume - 1) < 1e-12, 'volume');
    return { lost: 1 - s.area / s0.area, speed: s.vmean, damage: mean([...rstate.d].filter((_, i) => c[i] > 0.5)), pressure: -mean([...rstate.sxx].map((v, i) => (v + rstate.syy[i]) / 2).filter((_, i) => c[i] > 0.5)),
      ...(e && { sN: noise(e, e.sN) / 1e3, tau: noise(e, e.tau) / 1e3 }) };
  });
  const show = (k, f = 1, n = 3) => [cells, edges, even].map(q => (f * q[k]).toFixed(n)).join(' / ');
  t.diagnostic(`damage in the cells / at the edges / with stress evened out: ice area lost ${show('lost', 100, 2)} %, mean speed ${show('speed', 100, 1)} cm/s, damage ${show('damage')}, pressure ${show('pressure', 1e-3, 1)} kPa`);
  t.diagnostic(`noise at the edges, without and with the evening out: normal stress ${edges.sN.toFixed(1)} / ${even.sN.toFixed(1)} kPa, shear stress ${edges.tau.toFixed(1)} / ${even.tau.toFixed(1)} kPa`);
  for (const q of [edges, even]) for (const [k, most] of [['lost', 0.1], ['speed', 0.1], ['damage', 0.1], ['pressure', 0.3]]) assert.ok(Math.abs(q[k] / cells[k] - 1) < most, `${k}: ${q[k]}, ${cells[k]} with damage in the cells`);
  assert.ok(even.sN < 0.6 * edges.sN && even.tau < 0.6 * edges.tau, 'less noise');
});
