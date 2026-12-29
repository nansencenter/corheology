// Stress, damage and damping on the nodes: the nodal scheme (src/model/nodal.js) with BBM.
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
import { createNodalModel } from '../src/model/nodal.js';
import { cellOperator, cellStrainRate, cellForce } from '../src/numerics/cells.js';
import { PHYSICS } from '../src/physics/momentum.js';
import { byId, paramValues } from '../src/rheology/index.js';

const bbm = byId('bbm'), p = paramValues(bbm), h = 20e3, L = 20 * h, dt = 900;
const wind = (windSpeed, windDir) => ({ windSpeed, windDir, Ca: 2.125e-3, Cw: 6.1625e-3, turn: 20 });
// a square of compact ice, 1 m thick, with a coast all around; or open water on the right
const box = right => generateMesh({ rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', right, 'closed', 'closed'], sharp: true }] }, { h });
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
  const mesh = box('closed'), pp = { ...p, slowDamage: 0 };  // without the time scale of damage, which depends on the cell
  for (const [name, [ux, uy, vx, vy]] of [['shear and closing', [-1e-7, 5e-7, 0, -5e-8]], ['opening, with rotation', [2e-8, -4e-7, 3e-7, 1e-8]]]) {
    const m = model(createNodalModel, mesh, { params: pp, flow: (x, y) => [ux * (x - L / 2) + uy * (y - L / 2), vx * (x - L / 2) + vy * (y - L / 2)] });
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
      if (Math.hypot(x[i] - L / 2, y[i] - L / 2) > 0.25 * L) continue;
      n++;
      for (const k of ['sxx', 'syy', 'sxy']) worst = Math.max(worst, Math.abs(rstate[k][i] - one[k][0]) / Math.hypot(one.sxx[0], one.syy[0], one.sxy[0]));
      worst = Math.max(worst, Math.abs(rstate.d[i] - one.d[0]));
    }
    t.diagnostic(`${name}: damage ${one.d[0].toFixed(3)}, σ11 ${(one.sxx[0] / 1e3).toFixed(2)} kPa; ${n} cells, off by ${worst.toExponential(1)}`);
    assert.ok(n > 60 && one.d[0] > 0.1 && worst < 1e-6, `${name}: ${worst}`);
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

// Without damping, 3 % of the area of this ice would ridge. It would also give way if the
// open water along the coast passed no force on (numerics/cells.js)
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

test('damping: against the displacement since the start of the step, with the stiffness of the ice', () => {
  // ice with a stiffness but no stress, and steps so short that only the damping acts on it
  const E = 1e13, N = 8, tau = 0.05, mesh = box('closed'), calm = { ...wind(0, 0), Cw: 0 };
  const soft = { createState: () => ({}), substeps: () => N, stress() {}, stiffness: (ctx, out) => { out.fill(E); } };
  const run = (rheology, opts, later = {}) => {
    const m = createNodalModel(mesh, full(mesh, 0.9, x => 1 + x / L), mesh.inside, rheology, { h, ...opts }), s = m.state;
    let q = 1;
    const rand = () => { q = (q * 16807) % 2147483647; return 0.2 * q / 2147483647 - 0.1; };   // −0.1..0.1 m/s
    for (let i = m.outline.no; i < s.x.length; i++) { s.us[i] = rand(); s.vs[i] = rand(); }
    m.setOptions(later);
    return m;
  };
  // the same by hand, with the displacement in metres
  const byHand = (m, damping) => {
    const { x, y, a, V, us, vs, mesh: cells, h: thick } = m.state, n = x.length, F = () => new Float64Array(n), { no } = m.outline;
    const op = cellOperator(x, y, cells, no, new Uint8Array(n), thick, F().fill(damping * E)), U = [us.slice(), vs.slice()], D = [F(), F()], f = [F(), F()];
    for (let k = 0; k < N; k++) {
      const sum = new Float64Array(4 * n);
      cellStrainRate(op, ...D, F(), F(), F(), sum);
      f.forEach(a => a.fill(0));
      cellForce(op, F(), F(), F(), ...D, sum, ...f);
      for (let i = no; i < n; i++) for (const c of [0, 1]) {
        U[c][i] += tau * f[c][i] / (PHYSICS.rhoIce * V[i] / a[i] * cells.area[i]);
        D[c][i] += tau * U[c][i];
      }
    }
    return U;
  };
  const far = ([a, b], [c, d]) => Math.max(...a.map((v, i) => Math.hypot(v - c[i], b[i] - d[i])));
  for (const [name, rheology, opts, later, damping] of [['default', soft, {}, {}, 0.3], ['chosen', soft, { damping: 0.1 }, {}, 0.1],
    ['changed', soft, {}, { damping: 0.5 }, 0.5], ['none', soft, {}, { damping: 0 }, 0], ['rheology without stiffness', { ...soft, stiffness: undefined }, {}, {}, 0]]) {
    const m = run(rheology, opts, later), start = [m.state.us.slice(), m.state.vs.slice()], want = byHand(m, damping);
    for (let k = 0; k < 2; k++) {                          // the second step starts from zero displacement again
      const next = k ? byHand(m, damping) : want;
      m.step(N * tau, calm, {});
      assert.ok(far([m.state.us, m.state.vs], next) < 1e-4, `${name}, step ${k}: off by ${far([m.state.us, m.state.vs], next)} m/s`);
    }
    assert.ok(damping > 0 ? far(want, start) > 0.05 : far(want, start) === 0, `${name}: the velocity changes by up to ${far(want, start)} m/s`);
  }
});

test('stress scales with the area of its own cell, in ice next to open water too', () => {
  // the rheology leaves the stress alone; loose ice on the left, each node with its own velocity
  const mesh = box('closed'), ice = full(mesh, 0.5), { x, tri } = mesh;
  for (let e = 0; e < ice.c.length; e++) if (x[tri[3 * e]] > L / 2) ice.c[e] = ice.h[e] = 0;
  const lazy = { createState: n => ({ sxx: new Float64Array(n), syy: new Float64Array(n), sxy: new Float64Array(n) }), stress() {} };
  const m = createNodalModel(mesh, ice, mesh.inside, lazy, { h, remeshOn: false, flow: (x, y) => [0.1 * Math.sin(x + y), 0.1 * Math.cos(3 * x - y)] });
  const s = m.state, n = s.x.length, { no } = m.outline, F = () => new Float64Array(n);
  for (const [q, k] of ['sxx', 'syy', 'sxy'].entries()) s.rstate[k].forEach((_, i, arr) => { arr[i] = s.a[i] > 0 ? 1 + q + Math.sin(i) : 0; });
  const before = structuredClone(s.rstate), icy = s.a.map(a => +(a > 0));
  const op = cellOperator(s.x, s.y, s.mesh, no, Uint8Array.from(icy, (is, i) => +(i >= no && !is)), s.h), exx = F(), eyy = F();
  m.step(dt, null, {});
  cellStrainRate(op, s.u, s.v, exx, eyy, F());
  let cells = 0, most = 0;
  for (let i = no; i < n; i++) {
    const r = 1 / (1 + dt * (exx[i] + eyy[i]));
    if (icy[i]) { cells++; most = Math.max(most, Math.abs(r - 1)); }
    for (const [k, arr] of Object.entries(before)) assert.ok(Math.abs(s.rstate[k][i] - r * arr[i]) < 1e-12, `${k} at node ${i}: ${s.rstate[k][i]} from ${arr[i]}, area × ${1 / r}`);
  }
  assert.ok(cells > 100 && cells < 0.7 * (n - no) && most > 0.002, `${cells} cells with ice, area changes by up to ${most}`);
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
// zigzags from node to node shows here, not in the strain rate of the cells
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
  assert.ok(n.median < 3 * e.median, `median deformation ${n.median}, ${e.median} per day with elements; without damping seven times as much`);
});
