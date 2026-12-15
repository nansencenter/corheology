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

test('sub-steps: stress is called N times with dt / N; free-drift result is unchanged', () => {
  const calls = [];
  const sub = { ...byId('freedrift'), id: 'sub', substeps: () => 10,
    stress(ctx) { calls.push(ctx.dt); ctx.sxx.fill(0); ctx.syy.fill(0); ctx.sxy.fill(0); } };
  // no remeshing: the two meshes must keep the same nodes to be compared node by node
  const a = createModel(mesh, ice, mesh.inside, byId('freedrift'), { remeshOn: false });
  const b = createModel(mesh, ice, mesh.inside, sub, { remeshOn: false });
  for (let k = 0; k < 96; k++) { a.step(900, wind, {}); b.step(900, wind, {}); }
  assert.equal(calls.length, 960);
  assert.ok(calls.every(d => d === 90));
  assert.equal(b.stats().substeps, 10);
  // same steady state: 10 short implicit steps vs one long one differ only in the transient
  const { u, v } = a.state, ub = b.state.u, vb = b.state.v;
  let dmax = 0, smax = 0;
  for (let i = 0; i < u.length; i++) {
    dmax = Math.max(dmax, Math.hypot(u[i] - ub[i], v[i] - vb[i])); smax = Math.max(smax, Math.hypot(u[i], v[i]));
  }
  assert.ok(dmax < 0.02 * smax, `velocities differ by ${dmax} (max speed ${smax})`);
});

test('the pile-up guard applies only to rheologies that ask for it', () => {
  const noGuard = { ...byId('freedrift'), id: 'noguard', pileGuard: false };
  const m = createModel(mesh, ice, mesh.inside, noGuard, { maxPile: 2, remeshOn: false });
  const g = createModel(mesh, ice, mesh.inside, byId('freedrift'), { maxPile: 2, remeshOn: false });
  for (let k = 0; k < 200; k++) { m.step(900, wind, {}); g.step(900, wind, {}); }
  const slab = st => { let mx = 0; const { c, h } = st; for (let e = 0; e < c.length; e++) if (c[e] > 0) mx = Math.max(mx, h[e] / c[e]); return mx; };
  assert.ok(slab(m.state) > slab(g.state), `no guard ${slab(m.state)} vs guard ${slab(g.state)}`);
});

test('slab form: free drift does not depend on concentration (same slab thickness)', () => {
  const half = { c: ice.c.map(c => (c > 0 ? 0.5 : 0)), h: ice.c.map(c => (c > 0 ? 0.5 : 0)) };
  const full = { c: ice.c.map(c => (c > 0 ? 1 : 0)), h: ice.c.map(c => (c > 0 ? 1 : 0)) };
  // one step; nodes stopped by the free-drift pile guard (which depends on c) left out
  const go = i => { const m = createModel(mesh, i, mesh.inside, byId('freedrift'), { remeshOn: false }); m.step(900, wind, {}); return m.state; };
  const a = go(half), b = go(full);
  let diff = 0, top = 0, n = 0;
  for (let i = 0; i < a.u.length; i++) {
    if (!(a.u[i] || a.v[i]) || !(b.u[i] || b.v[i])) continue;
    n++; diff = Math.max(diff, Math.hypot(a.u[i] - b.u[i], a.v[i] - b.v[i])); top = Math.max(top, Math.hypot(b.u[i], b.v[i]));
  }
  assert.ok(n > 0.5 * a.u.length && top > 0.01 && diff < 1e-9 * top, `largest difference ${diff} m/s over ${n} nodes`);
});

test('stress scales with the area ratio, like c and h (as in the neXtSIM code)', () => {
  // a rheology that only carries a constant stress (and applies none)
  const keep = {
    id: 'keep', name: 'keep', params: {},
    createState: ne => ({ sxx: new Float64Array(ne).fill(1e3), syy: new Float64Array(ne).fill(-2e3), sxy: new Float64Array(ne).fill(5e2) }),
    stress(ctx) { ctx.sxx.fill(0); ctx.syy.fill(0); ctx.sxy.fill(0); },
  };
  const m = createModel(mesh, ice, mesh.inside, keep, { remeshOn: false, exportEvery: 1e9 });
  const area = st => { const { x, y, tri } = st, out = [];
    for (let e = 0; e < tri.length / 3; e++) { const [a, b, c] = [tri[3 * e], tri[3 * e + 1], tri[3 * e + 2]];
      out.push(((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2); } return out; };
  const a0 = area(m.state), c0 = Float64Array.from(m.state.c);
  m.step(900, wind, {});
  const a1 = area(m.state), { sxx, syy, sxy } = m.state.rstate;
  let n = 0;
  for (let e = 0; e < a0.length; e++) {
    const r = a0[e] / a1[e];
    if (c0[e] > 0) {
      if (Math.abs(r - 1) > 1e-4) n++;
      assert.ok(Math.abs(sxx[e] - 1e3 * r) < 1e-9 && Math.abs(syy[e] + 2e3 * r) < 1e-9 && Math.abs(sxy[e] - 5e2 * r) < 1e-9);
    } else assert.equal(sxx[e], 1e3, 'open water: unchanged');
  }
  assert.ok(n > 100, 'triangles changed area');
});

test('nodes move with the mean velocity of the sub-steps; the solver keeps its last one', () => {
  const calls = [];
  // a rheology without stress, 4 sub-steps: drag spins the ice up from rest,
  // so the mean of the sub-step velocities is below the last one
  const sub = { ...byId('freedrift'), id: 'sub4', pileGuard: false, substeps: () => 4,
    stress(ctx) { calls.push(1); ctx.sxx.fill(0); ctx.syy.fill(0); ctx.sxy.fill(0); } };
  const m = createModel(mesh, ice, mesh.inside, sub, { remeshOn: false, exportEvery: 1e9 });
  const x0 = Float64Array.from(m.state.x), y0 = Float64Array.from(m.state.y);
  m.step(900, wind, {});
  const { x, y, u, v, us, vs, fixed } = m.state;
  let n = 0, sm = 0, sl = 0;
  for (let i = 0; i < x.length; i++) {
    assert.ok(Math.abs(x[i] - x0[i] - 900 * u[i]) < 1e-6 && Math.abs(y[i] - y0[i] - 900 * v[i]) < 1e-6, `node ${i} moved by u × dt`);
    if (fixed[i] || !(Math.hypot(us[i], vs[i]) > 1e-3)) continue;
    n++; sm += Math.hypot(u[i], v[i]); sl += Math.hypot(us[i], vs[i]);
  }
  assert.equal(calls.length, 4);
  assert.ok(n > 100 && sm < 0.95 * sl, `mean speed ${sm / n} vs last sub-step ${sl / n} m/s`);
});
