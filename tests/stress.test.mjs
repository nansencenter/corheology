// Stress at the edges and damage in the cells: the nodal scheme (src/model/nodal.js) with BBM.
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { makeThickness } from '../src/geo/field.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh, OPEN } from '../src/mesh/generate.js';
import { initialIce } from '../src/model/init.js';
import { createModel } from '../src/model/model.js';
import { createNodalModel } from '../src/model/nodal.js';
import { relieve } from '../src/model/nodalsteps.js';
import { edgeOperator, edgeStrainRate, edgeMean, cellMean, which } from '../src/numerics/edges.js';
import { byId, paramValues } from '../src/rheology/index.js';

const bbm = byId('bbm'), p = paramValues(bbm), h = 20e3, L = 20 * h, dt = 900;
const wind = (windSpeed, windDir) => ({ windSpeed, windDir, Ca: 2.125e-3, Cw: 6.1625e-3, turn: 20 });
// a square of compact ice, 1 m thick, with a coast all around; or open water on the right
const box = (right, L = 20 * h) => generateMesh({ rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', right, 'closed', 'closed'], sharp: true }] }, { h });
const full = (mesh, c = 1, thick = () => 1) => {
  const { x, tri } = mesh, ne = tri.length / 3;
  return { c: new Float64Array(ne).fill(c), h: Float64Array.from({ length: ne }, (_, e) => c * thick((x[tri[3 * e]] + x[tri[3 * e + 1]] + x[tri[3 * e + 2]]) / 3)) };
};
const model = (create, mesh, opts) => create(mesh, full(mesh), mesh.inside, bbm, { h, params: p, ...opts });
const mean = a => a.reduce((s, v) => s + v, 0) / a.length;

// all ice is accounted for, and the memory of the rheology is sound; there is none without ice
function check(m, s0) {
  const s = m.stats(), { x, a, rstate } = m.state;
  assert.ok(Math.abs((s.volume + s.exported.volume) / s0.volume - 1) < 1e-12, 'volume');
  assert.ok(Math.abs((s.area + s.exported.area + s.ridged) / s0.area - 1) < 1e-12, 'area');
  for (const [k, arr] of Object.entries(rstate)) {
    assert.equal(arr.length, x.length, k);
    assert.ok(arr.every((v, i) => Number.isFinite(v) && (a[i] > 0 || v === 0)), k);
  }
  assert.ok(rstate.d.every(d => d >= 0 && d < 1), 'damage from 0 to 1');
  return s;
}

test('in a uniform flow, every cell follows the rheology like a single piece of ice', t => {
  // Far from the coast: a cell with other stress changes those around it a little, through the edges that they share.
  // Without the time scale of damage, which depends on the size of the cell
  const mid = 0.75 * L, mesh = box('closed', 2 * mid);
  const flows = [['shear and closing', [-1e-7, 5e-7, 0, -5e-8]], ['opening, with rotation', [2e-8, -4e-7, 3e-7, 1e-8]], ['shear and closing, γ = 0', [-1e-7, 5e-7, 0, -5e-8], 0], ['shear and closing, γ = 35°', [-1e-7, 5e-7, 0, -5e-8], 35]];
  // damage at the edges: the same in such a flow. The evening out brings the influence of the coast one edge further in per step
  const runs = [...[{}, { damageAt: 'edges' }].flatMap(opts => flows.map(f => [opts, 1e-6, ...f])), [{ damageAt: 'edges', evenOut: 0.5 }, 1e-5, ...flows[0]]];
  for (const [opts, most, name, [ux, uy, vx, vy], gamma = p.gamma] of runs) {
    const pp = { ...p, slowDamage: 0, gamma };
    const m = createNodalModel(mesh, full(mesh), mesh.inside, bbm, { h, params: pp, ...opts, flow: (x, y) => [ux * (x - mid) + uy * (y - mid), vx * (x - mid) + vy * (y - mid)] });
    const F = v => Float64Array.of(v), one = bbm.createState(1, pp), out = [F(0), F(0), F(0)], work = {};
    let c = 1, thick = 1;
    for (let k = 0; k < 24; k++) {
      m.step(dt, null, pp);
      const ctx = { ne: 1, dt, res: m.stats().res, size: F(h), p: pp, state: one, c: F(c), h: F(thick), work,
        exx: F(ux), eyy: F(vy), exy: F((uy + vx) / 2), sxx: out[0], syy: out[1], sxy: out[2] };
      bbm.prepare(ctx);
      ctx.dt = dt / p.nsub;
      for (let q = 0; q < p.nsub; q++) bbm.stress(ctx);
      const r = 1 / ((1 + dt * ux) * (1 + dt * vy) - dt * dt * uy * vx);   // old / new area
      for (const s of [one.sxx, one.syy, one.sxy]) s[0] *= r;
      c = Math.min(1, c * r); thick *= r;
    }
    const { x, y, rstate } = m.state;
    let n = 0, worst = 0;
    for (let i = m.outline.no; i < x.length; i++) {
      if (Math.hypot(x[i] - mid, y[i] - mid) > 0.25 * L) continue;
      n++;
      for (const k of ['sxx', 'syy', 'sxy']) worst = Math.max(worst, Math.abs(rstate[k][i] - one[k][0]) / Math.hypot(one.sxx[0], one.syy[0], one.sxy[0]));
      worst = Math.max(worst, Math.abs(rstate.d[i] - one.d[0]));
    }
    t.diagnostic(`${name}, damage ${opts.damageAt ? 'at the edges' : 'in the cells'}${opts.evenOut ? ', stress evened out' : ''}: ${one.d[0].toFixed(3)}, σ11 ${(one.sxx[0] / 1e3).toFixed(2)} kPa; ${n} cells, off by ${worst.toExponential(1)}`);
    assert.ok(n > 60 && one.d[0] > 0.1 && worst < most, `${name}: ${worst}`);
  }
});

test('ice that does not break stays in a closed box, with the same stress as in the element scheme', t => {
  const mesh = box('closed'), strong = { ...p, cref: 1e15 }, f = wind(10, 0);
  const [e, n] = [createModel, createNodalModel].map(create => {
    const m = model(create, mesh, { params: strong }), { x, y } = m.state, x0 = x.slice(), y0 = y.slice();
    // stress along the wind, in five strips from the lower to the upper coast. It swings slowly
    // in both schemes: mean over the second half of the day
    const s = m.state, strips = Array.from({ length: 5 }, () => []);
    for (let k = 0; k < 96; k++) {
      m.step(dt, f, strong);
      if (k >= 48) s.c.forEach((c, i) => {
        if (!(c > 0)) return;
        const at = s.c.length === s.x.length ? s.y[i] : (s.y[s.tri[3 * i]] + s.y[s.tri[3 * i + 1]] + s.y[s.tri[3 * i + 2]]) / 3;
        strips[Math.min(4, Math.floor(5 * at / L))].push(s.rstate.syy[i]);
      });
    }
    return { moved: Math.max(...Array.from(x0, (_, i) => Math.hypot(s.x[i] - x0[i], s.y[i] - y0[i]))), stress: strips.map(mean) };
  });
  t.diagnostic(`moved by up to ${n.moved.toFixed(1)} m (elements ${e.moved.toFixed(1)} m); stress ${[n, e].map(q => q.stress.map(v => (v / 1e3).toFixed(1)).join(' ')).join(' kPa; elements ')} kPa`);
  assert.ok(n.moved < 25, `moved by ${n.moved} m; free drift: 17 km`);
  n.stress.forEach((v, k) => assert.ok(Math.abs(v - e.stress[k]) < 0.05 * e.stress[4] * -1, `strip ${k}: ${v} Pa, ${e.stress[k]} Pa with elements`));
});

// With the stress in the cells, which do not feel nodes that zigzag, 3 % of the area of this ice would
// ridge. It would also give way if the open water along the coast passed no force on (numerics/edges.js)
test('ice that can break holds in a closed box against a wind of 10 m/s, as in the element scheme', t => {
  const [e, n] = [createModel, createNodalModel].map(create => {
    const m = model(create, box('closed')), s0 = m.stats();
    for (let k = 0; k < 96; k++) m.step(dt, wind(10, 0), p);
    const s = create === createModel ? m.stats() : check(m, s0), { d } = m.state.rstate;
    return { lost: 1 - s.area / s0.area, speed: s.vmean, broken: d.filter(q => q > 0.5).length / d.length };
  });
  t.diagnostic(`nodes / elements: ${(100 * n.lost).toFixed(3)} / ${(100 * e.lost).toFixed(3)} % of the ice ridged, mean speed ${(1e3 * n.speed).toFixed(2)} / ${(1e3 * e.speed).toFixed(2)} mm/s, `
    + `damage above 0.5 in ${(100 * n.broken).toFixed(0)} / ${(100 * e.broken).toFixed(0)} % of the cells`);
  assert.ok(n.broken > 0.2, 'it does break where the wind pulls it off the coast');
  assert.ok(n.lost < 1e-3 && e.lost < 1e-3 && n.speed < 1e-3, `${n.lost} ridged, ${e.lost} with elements, ${n.speed} m/s`);
});

// The edges of the ice in the model m, in the order in which the rheology gets them (as in nodal.js)
function edges({ state: { x, y, a, h, mesh }, outline: { no, type } }) {
  const cells = which(x.length, i => a[i] > 0), water = Uint8Array.from(x, (_, i) => (i < no ? type[i] === OPEN : a[i] === 0));
  return { cells, op: edgeOperator(x, y, mesh, no, water, Float64Array.from(cells, i => h[i]), cells) };
}

test('an edge keeps its memory as long as its two nodes are neighbours; a new one starts with the mean of its cells', t => {
  // The rheology writes a new number for each edge in each step. Loose ice on the left, in a flow that shears it, takes some
  // of it out through the open boundary, and draws nodes apart and together
  const mesh = box('open'), ice = full(mesh, 0.5), { x: X, tri } = mesh;
  for (let e = 0; e < ice.c.length; e++) if (X[tri[3 * e]] > 0.7 * L) ice.c[e] = ice.h[e] = 0;
  let got, next = 1;
  const marks = { createState: n => ({ mark: new Float64Array(n) }), stress({ ne, state: { mark } }) { for (let e = 0; e < ne; e++) { got.push(mark[e]); mark[e] = next++; } } };
  const flow = (x, y, t) => [0.3 + 2e-6 * (x - L / 2) + 0.2 * Math.sin(y / 40e3 + t / 3e4), 0.3 * Math.sin(x / 50e3) - 1.5e-6 * (y - L / 2)];
  const m = createNodalModel(mesh, ice, mesh.inside, marks, { h, flow }), s = m.state, count = { kept: 0, new: 0, gone: 0 };
  // nodes are recognized by where they must be after the step
  const place = (x, y) => `${x} ${y}`;
  let id = new Map(Array.from(s.x, (x, i) => [place(x, s.y[i]), i])), ids = s.x.length, last = new Map();
  for (let k = 0; k < 250; k++) {
    const { cells, op } = edges(m), who = Array.from(s.x, (x, i) => id.get(place(x, s.y[i])) ?? ids++), n = op.volume.length;
    const key = e => { const [a, b] = op.ends.subarray(2 * e, 2 * e + 2); return `${Math.min(who[a], who[b])} ${Math.max(who[a], who[b])}`; };
    const start = edgeMean(op, Float64Array.from(cells, i => s.rstate.mark[i]), new Float64Array(n)), now = new Map(), first = next, there = Array.from(s.x, (x, i) => [x, s.y[i]]), time = s.time;
    got = [];
    m.step(dt, null, {});
    assert.equal(got.length, n);
    for (let e = 0; e < n; e++) {
      const old = last.get(key(e));
      assert.equal(got[e], old ?? start[e], `step ${k}, edge ${e}`);
      if (k > 0) count[old === undefined ? 'new' : 'kept']++;
      now.set(key(e), first + e);
    }
    if (k > 0) for (const q of last.keys()) if (!now.has(q)) count.gone++;
    last = now;
    id = new Map(there.flatMap(([x, y], i) => { const [u, v] = flow(x, y, time); return [[place(x + u * dt, y + v * dt), who[i]], [place(x, y), who[i]]]; }));
  }
  const { renoding: r, exported } = m.stats();
  t.diagnostic(`${count.kept} edges kept, ${count.new} new, ${count.gone} gone; ${r.inserted} nodes added, ${r.removed} removed, ${(exported.area / 1e6).toFixed(0)} km² of ice left`);
  assert.ok(count.new > 200 && count.gone > 200 && count.kept > 50 * count.new && r.inserted > 10 && r.removed > 10 && exported.area > 0);
});

test('an edge loses stress by the mean of what its two cells lose, and gets the mean of the pressure they add', () => {
  // cells: 0 whole; 1 broken; 2 broken, adds pressure. Edges between 0–0, 0–1, 0–2, 1–2 and 2–2
  const keep = [1, 0.6, 0.8], held = [0, 0, -0.6], pair = [0, 0, 0, 1, 0, 2, 1, 2, 2, 2], F = v => new Float64Array(5).fill(v);
  const s = [F(-3), F(-1), F(2)];
  relieve({ pair }, keep, held, ...s, 1, 5);
  const want = [[1, 0], [0.8, 0], [0.9, -0.3], [0.7, -0.3], [0.8, -0.6]];   // what is left of the stress, and what is added
  want.forEach(([part, more], e) => [-3 * part + more, -part + more, 2 * part].forEach((v, k) => assert.ok(Math.abs(s[k][e] - v) < 1e-14, `edge ${e}: ${s[k][e]}, not ${v}`)));
});

test('stress scales with the area of its own edge, in ice next to open water too; the cells get the mean of their edges', () => {
  // the rheology leaves the stress alone; loose ice on the left, each node with its own velocity
  const mesh = box('closed'), ice = full(mesh, 0.5), { x, tri } = mesh;
  for (let e = 0; e < ice.c.length; e++) if (x[tri[3 * e]] > L / 2) ice.c[e] = ice.h[e] = 0;
  const lazy = { createState: n => ({ sxx: new Float64Array(n), syy: new Float64Array(n), sxy: new Float64Array(n), other: new Float64Array(n) }), stress() {} };
  const m = createNodalModel(mesh, ice, mesh.inside, lazy, { h, remeshOn: false, flow: (x, y) => [0.1 * Math.sin(x + y), 0.1 * Math.cos(3 * x - y)] });
  const s = m.state, { cells, op } = edges(m), n = op.volume.length, F = n => new Float64Array(n);
  for (const [q, k] of Object.keys(s.rstate).entries()) s.rstate[k].forEach((_, i, arr) => { arr[i] = s.a[i] > 0 ? 1 + q + Math.sin(i) : 0; });
  const before = structuredClone(s.rstate), pick = a => { const to = F(cells.length + 1); cells.forEach((i, k) => { to[k] = a[i]; }); return to; };
  m.step(dt, null, {});
  const e = [F(n), F(n), F(n)];
  edgeStrainRate(op, pick(s.u), pick(s.v), ...e);
  const r = e[0].map((v, k) => 1 / (1 + dt * (v + e[1][k])));   // old / new area
  assert.ok(cells.length > 100 && cells.length < 0.7 * (s.x.length - m.outline.no) && Math.max(...r.map(q => Math.abs(q - 1))) > 0.002, `${cells.length} cells with ice`);
  for (const [k, arr] of Object.entries(before)) {
    const want = F(cells.length);
    cellMean(op, edgeMean(op, pick(arr), F(n)).map((v, q) => (k === 'other' ? v : r[q] * v)), want);
    cells.forEach((i, c) => assert.ok(Math.abs(s.rstate[k][i] - want[c]) < 1e-12, `${k} at node ${i}: ${s.rstate[k][i]}, ${want[c]} expected`));
    s.a.forEach((a, i) => assert.ok(a > 0 || s.rstate[k][i] === 0));
  }
});

test('a rheology that needs no sub-steps: from rest, ice without stress moves as in free drift', () => {
  // in one long step, the drag of the old velocity would let it become far too fast
  const mesh = box('closed'), none = { createState: () => ({}), stress() {} };
  const [a, b] = [none, byId('freedrift')].map(rheology => {
    const m = createNodalModel(mesh, full(mesh, 0.5), mesh.inside, rheology, { h });
    m.step(dt, wind(20, 0), {});
    assert.equal(m.stats().substeps, 1);
    return m.state;
  });
  assert.ok(Math.max(...a.v) > 0.2 && Math.max(...a.v) < 0.6, `up to ${Math.max(...a.v)} m/s`);
  for (const k of ['us', 'vs', 'u', 'v', 'x', 'y']) assert.deepEqual(a[k], b[k], k);
});

test('ice that leaves through the open boundary takes its stress and damage along', () => {
  const m = model(createNodalModel, box('open')), s0 = m.stats();
  for (let k = 0; k < 192; k++) m.step(dt, wind(20, 90), p);
  const s = check(m, s0);
  assert.ok(s.exported.volume > 0.02 * s0.volume && s.renoding.inserted > 5, `${s.exported.volume / s0.volume} exported, ${s.renoding.inserted} nodes added`);

  // for the map: per node, like c and h
  const { sxx, syy, sxy, d } = m.state.rstate, F = m.fields(), near = (a, b, most) => Math.abs(a - b) <= 1e-6 * most;
  for (const k of ['sN', 'tau', 'd', 'div', 'shear']) assert.equal(F[k].length, d.length, k);
  d.forEach((v, i) => assert.ok(near(F.d[i], v, 1) && near(F.sN[i], (sxx[i] + syy[i]) / 2, 1e5)
    && near(F.tau[i], Math.hypot((sxx[i] - syy[i]) / 2, sxy[i]), 1e5), `node ${i}`));
});

test('what is the same in all ice stays the same, however the ice moves between nodes', () => {
  // loose ice in free drift, which carries along whatever is in the memory of the rheology
  const mesh = box('open'), m = createNodalModel(mesh, full(mesh, 0.1), mesh.inside, byId('freedrift'), { h, flow: (x, y, t) => [0.2 + 1.5e-6 * (x - L / 2), 1.5e-6 * (y - L / 2) + 0.2 * Math.sin(x / 60e3 + t / 4e4)] });
  const s = m.state;
  s.rstate = { mark: s.a.map(a => (a > 0 ? 0.7 : 0)) };
  let icy = 0, most = 0;
  for (let k = 0; k < 300; k++) {
    m.step(dt);
    s.a.forEach((a, i) => { icy += a > 0 ? 1 : -1; assert.ok(Math.abs(s.rstate.mark[i] - (a > 0 ? 0.7 : 0)) < 1e-12, `step ${k}, node ${i}: ${s.rstate.mark[i]}, ${a} m² of ice`); });
    most = Math.max(most, s.a.reduce((n, a, i) => n + (i >= m.outline.no && a === 0 ? 1 : 0), 0));
  }
  const { renoding, exported } = m.stats();
  assert.ok(renoding.inserted > 20 && renoding.removed > 5 && exported.area > 0 && most > 20, `${renoding.inserted} nodes added, ${renoding.removed} removed, ${most} without ice`);
});

test('a node with too little ice gives the damage away with the ice', () => {
  // at rest: no exchange between the cells and no renoding, only the rule for less than 5 % ice
  const mesh = box('closed'), m = createNodalModel(mesh, full(mesh, 0.5), mesh.inside, byId('freedrift'), { h, flow: () => [0, 0] });
  const s = m.state, { no } = m.outline, amount = () => s.a.reduce((q, a, i) => q + a * s.rstate.d[i], 0);
  s.rstate = { d: s.a.map((a, i) => (a > 0 ? 0.5 + 0.4 * Math.sin(i) : 0)) };
  const thin = s.a.reduce((list, a, i) => (i >= no && i % 25 === 0 ? [...list, i] : list), []);
  for (const i of thin) { s.a[i] *= 0.06; s.V[i] *= 0.06; }  // 3 % ice
  const before = amount(), d = s.rstate.d.slice();
  m.step(dt);
  assert.ok(thin.length > 10 && thin.every(i => s.a[i] === 0 && s.rstate.d[i] === 0), `${thin.length} nodes became open water`);
  assert.ok(s.rstate.d.some((v, i) => v !== d[i] && s.a[i] > 0), 'their neighbours get some of the damage');
  assert.ok(Math.abs(amount() / before - 1) < 1e-13, `damage × ice area: ${amount()} from ${before}`);
});

test('velocity at the start of the next step: rest where the coast stopped the ice, that of the ice nearby in open water', () => {
  // loose ice on the left, in a wind that takes it to the lower coast
  const mesh = box('closed'), ice = full(mesh, 0.5), { x, tri } = mesh;
  for (let e = 0; e < ice.c.length; e++) if (x[tri[3 * e]] > L / 2) ice.c[e] = ice.h[e] = 0;
  const m = createNodalModel(mesh, ice, mesh.inside, bbm, { h, params: p, remeshOn: false }), s = m.state;
  let stopped = 0, water = 0, beside = 0;
  for (let k = 0; k < 96; k++) {
    const before = s.a.slice(), { nb } = s.mesh;
    m.step(dt, wind(10, 0), p);
    // open water moves like the mean of its neighbours, also beside ice that the coast has just stopped
    for (let i = m.outline.no; i < before.length; i++) {
      const near = [...nb.list.subarray(nb.start[i], nb.start[i + 1])];
      if (before[i] > 0 || !near.some(j => before[j] > 0 && s.v[j] === 0)) continue;
      beside++;
      assert.ok(Math.abs(s.v[i] - mean(near.map(j => s.v[j]))) < 0.01, `node ${i}: ${s.v[i]} m/s, neighbours ${near.map(j => s.v[j])}`);
    }
    for (let i = m.outline.no; i < before.length; i++) {
      const same = s.us[i] === s.u[i] && s.vs[i] === s.v[i];
      if (before[i] === 0) { assert.ok(same, `node ${i} in open water`); water += s.u[i] !== 0; }
      else if (s.u[i] === 0 && s.v[i] === 0) { assert.ok(same, `node ${i} at the coast`); stopped++; }
    }
  }
  assert.ok(stopped > 100 && water > 1000 && beside > 10, `${stopped} stopped, ${water} in open water, ${beside} of it beside ice that stopped`);
});

test('the rheology can change while the model runs: stress and damage start anew', () => {
  const m = model(createNodalModel, box('open')), s0 = m.stats(), s = m.state, free = byId('freedrift');
  const go = (steps, params) => { for (let k = 0; k < steps; k++) m.step(dt, wind(20, 90), params); };
  go(60, p);
  const damaged = check(m, s0) && s.rstate.d.filter(d => d > 0.1).length;
  m.setRheology(free, {});
  go(5, {});
  assert.equal(m.fields().d, undefined);
  m.setRheology(bbm, p);
  assert.ok(damaged > 50 && s.rstate.d.length === s.x.length && s.rstate.d.every(d => d === 0), `${damaged} cells were damaged`);
  go(5, p);
  check(m, s0);
  // the edges, too, forget their stress, even if the next rheology has the same names for it
  let most = 0;
  m.setRheology({ ...bbm, edgeStress({ state }) { for (const a of [state.sxx, state.syy, state.sxy]) for (const v of a) most = Math.max(most, Math.abs(v)); } }, p);
  assert.ok(Math.max(...Object.values(s.rstate).flatMap(a => [...a])) === 0);
  go(1, p);
  assert.equal(most, 0);
});

test('the largest thickness allowed in free drift is no limit with BBM, which resists ridging itself', () => {
  const [a, b] = [0.5, 20].map(maxPile => {
    const m = model(createNodalModel, box('closed'), { maxPile });
    for (let k = 0; k < 10; k++) m.step(dt, wind(10, 0), p);
    return m;
  });
  assert.ok(a.stats().ridged > 0, 'ice ridges: free drift would put nodes back');
  assert.deepEqual(a.state.x, b.state.x);
});

test('automatic number of sub-steps: as in the element scheme, and more where light ice is next to thick ice', () => {
  const mesh = box('closed'), pp = { ...p, nsub: 0 }, thick = x => (x < L / 2 ? 2 : 0.1);
  const steps = (create, ice) => { const m = create(mesh, ice, mesh.inside, bbm, { h, params: pp }); m.step(dt, wind(5, 0), pp); return m.stats().substeps; };
  const e = steps(createModel, full(mesh)), n = steps(createNodalModel, full(mesh)), mixed = steps(createNodalModel, full(mesh, 1, thick));
  assert.ok(Math.abs(n - e) <= 1, `${n} sub-steps, ${e} with elements`);   // the same triangles, the same ice
  assert.ok(mixed > 1.5 * n, `${mixed} sub-steps with light ice next to thick ice, ${n} without`);
});

// Median deformation rate of the triangles in the ice, away from the coast, per day. Motion that
// zigzags from node to node shows here, not in the mean strain rate of the cells
function deformation({ x, y, u, v, a, c, tri, fixed }) {
  const all = [];
  for (let q = 0; q < tri.length; q += 3) {
    const [i, j, k] = tri.subarray(q, q + 3), on = [i, j, k];
    if (a ? !on.every(n => a[n] > 0) : !(c[q / 3] > 0) || on.some(n => fixed[n])) continue;
    const A = (x[j] - x[i]) * (y[k] - y[i]) - (x[k] - x[i]) * (y[j] - y[i]);
    const dx = f => ((f[j] - f[i]) * (y[k] - y[i]) - (f[k] - f[i]) * (y[j] - y[i])) / A, dy = f => ((x[j] - x[i]) * (f[k] - f[i]) - (x[k] - x[i]) * (f[j] - f[i])) / A;
    all.push(86400 * Math.hypot(dx(u) + dy(v), dx(u) - dy(v), dy(u) + dx(v)));
  }
  return all.sort((p, q) => p - q)[all.length >> 1];
}

test('BBM on the Arctic: damage, drift, deformation and ridging as in the element scheme', t => {
  const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
  const mesh = generateMesh(buildDomain(makeGrid(J('sic_19980315.json'))), { h: 50e3 });
  const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
  const [e, n] = [createModel, createNodalModel].map(create => {
    const m = create(mesh, ice, mesh.inside, bbm, { h: 50e3, params: p }), s0 = m.stats();
    for (let k = 0; k < 96; k++) m.step(dt, wind(10, 180), p);
    const { c, rstate } = m.state, s = create === createModel ? m.stats() : check(m, s0);
    return { lost: 1 - s.area / s0.area, speed: s.vmean, damage: mean([...rstate.d].filter((_, i) => c[i] > 0.5)), hmax: s.hmax, substeps: s.substeps, median: deformation(m.state) };
  });
  t.diagnostic(`nodes / elements: ice area lost ${(100 * n.lost).toFixed(2)} / ${(100 * e.lost).toFixed(2)} %, mean speed ${(100 * n.speed).toFixed(1)} / ${(100 * e.speed).toFixed(1)} cm/s, `
    + `mean damage ${n.damage.toFixed(3)} / ${e.damage.toFixed(3)}, thickest ice ${n.hmax.toFixed(1)} / ${e.hmax.toFixed(1)} m, `
    + `median deformation ${n.median.toFixed(4)} / ${e.median.toFixed(4)} per day`);
  assert.equal(n.substeps, 200);
  // less ice ridges: opening and closing within one cell cancel, and a cell is twice as large as a triangle
  for (const [k, most] of [['lost', 0.3], ['speed', 0.1], ['damage', 0.1], ['hmax', 0.2]]) assert.ok(Math.abs(n[k] / e[k] - 1) < most, `${k}: ${n[k]}, ${e[k]} with elements`);
  assert.ok(n.median < 2 * e.median, `median deformation ${n.median}, ${e.median} per day with elements; seven times as much where nodes zigzag freely`);
});
