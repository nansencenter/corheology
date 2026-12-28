// The nodal scheme (src/model/nodal.js) in free drift. Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { makeThickness } from '../src/geo/field.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh } from '../src/mesh/generate.js';
import { GAP } from '../src/mesh/outline.js';
import { initialIce } from '../src/model/init.js';
import { createModel } from '../src/model/model.js';
import { createNodalModel } from '../src/model/nodal.js';
import { PHYSICS } from '../src/physics/momentum.js';
import { byId } from '../src/rheology/index.js';

const free = byId('freedrift');

// Tests with a given flow: a square, 30 cells wide, all closed but for the right side
const h = 20e3, L = 30 * h, dt = 2000;
const square = right => ({ rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', right, 'closed', 'closed'], sharp: true }] });
const meshes = { closed: generateMesh(square('closed'), { h }), open: generateMesh(square('open'), { h }) };
// c: concentration of the ice, 1 m thick; a number or a function of place
function model(flow, { right = 'closed', c = 1, ...opts } = {}) {
  const mesh = meshes[right], { x, y, tri } = mesh;
  const conc = Float64Array.from({ length: tri.length / 3 }, (_, e) => {
    const [i, j, k] = [tri[3 * e], tri[3 * e + 1], tri[3 * e + 2]];
    return typeof c === 'number' ? c : c((x[i] + x[j] + x[k]) / 3, (y[i] + y[j] + y[k]) / 3);
  });
  return createNodalModel(mesh, { c: conc, h: conc }, mesh.inside, free, { h, flow, ...opts });
}
const run = (m, steps, forcing) => { for (let k = 0; k < steps; k++) m.step(dt, forcing); return m; };

// all ice is accounted for: still there, exported, or (area only) ridged
function checkBudget(m, s0) {
  const s = m.stats();
  assert.ok(Math.abs((s.volume + s.exported.volume) / s0.volume - 1) < 1e-12, 'volume');
  assert.ok(Math.abs((s.area + s.exported.area + s.ridged) / s0.area - 1) < 1e-12, 'area');
  for (let i = 0; i < m.outline.no; i++) assert.ok(m.state.a[i] === 0 && m.state.V[i] === 0, 'no ice on the outline');
  return s;
}
// f(i) for every ice-carrying node with r < R from the centre of the square
function inner(m, R, f) {
  const { x, y } = m.state;
  let n = 0;
  for (let i = m.outline.no; i < x.length; i++) if (Math.hypot(x[i] - L / 2, y[i] - L / 2) < R) { f(i); n++; }
  assert.ok(n > 100, `${n} nodes`);
}

test('uniform translation changes neither concentration nor thickness', () => {
  const m = model(() => [0.2, 0.1], { c: (x, y) => 0.6 + 0.3 * Math.sin(x / 50e3) * Math.cos(y / 40e3), remeshOn: false });
  const c0 = m.state.c, h0 = m.state.h;
  run(m, 50);                                              // one cell width
  inner(m, 0.3 * L, i => assert.ok(Math.abs(m.state.c[i] - c0[i]) < 1e-9 && Math.abs(m.state.h[i] - h0[i]) < 1e-9, `node ${i}`));
});

test('rigid rotation: uniform ice stays uniform', () => {
  const R = 0.4 * L, t = 0.01;                             // a turning disc; angle per step
  const m = model((x, y) => {
    const X = x - L / 2, Y = y - L / 2;
    if (Math.hypot(X, Y) > R) return [0, 0];
    return [(X * Math.cos(t) - Y * Math.sin(t) - X) / dt, (X * Math.sin(t) + Y * Math.cos(t) - Y) / dt];
  }, { c: 0.8 });
  const s0 = m.stats();
  run(m, 100);
  inner(m, R - 4 * h, i => assert.ok(Math.abs(m.state.c[i] - 0.8) < 1e-9 && Math.abs(m.state.h[i] - 0.8) < 1e-9, `node ${i}: ${m.state.c[i]}`));
  checkBudget(m, s0);
});

test('converging flow: concentration rises to 1, then the ice gets thicker', () => {
  const k = 0.002 / dt, m = model((x, y) => [-k * (x - L / 2), -k * (y - L / 2)], { c: 0.8, remeshOn: false }), s0 = m.stats();
  for (const steps of [40, 80]) {                          // 40, then 120 in total
    run(m, steps);
    const exact = 0.8 / (1 - k * dt) ** (2 * m.state.time / dt);
    inner(m, 0.3 * L, i => {
      assert.ok(Math.abs(m.state.c[i] - Math.min(1, exact)) < 1e-9, `concentration ${m.state.c[i]}, ${Math.min(1, exact)} expected`);
      assert.ok(Math.abs(m.state.h[i] - exact) < 1e-9, `thickness ${m.state.h[i]}, ${exact} expected`);
    });
  }
  assert.ok(checkBudget(m, s0).ridged > 0);
});

// A known weakness (see the top of nodal.js): the cells of sliding nodes change
// their area, and compact ice ridges a little where they shrink.
test('shear without convergence ridges only little ice', t => {
  const R = 0.4 * L, turn = 0.004;                         // a vortex: angle per step at its centre
  const m = model((x, y) => {
    const X = x - L / 2, Y = y - L / 2, r = Math.hypot(X, Y), a = r < R ? turn * (1 - (r / R) ** 2) ** 2 : 0;
    return [(X * Math.cos(a) - Y * Math.sin(a) - X) / dt, (X * Math.sin(a) + Y * Math.cos(a) - Y) / dt];
  });
  const s0 = m.stats(), steps = 100;
  run(m, steps);
  const s = checkBudget(m, s0);
  // the shear r · d(angle)/dr, mean over the disc
  let shear = 0, n = 0, cmin = 1, csum = 0;
  inner(m, R, i => {
    const r = Math.hypot(m.state.x[i] - L / 2, m.state.y[i] - L / 2) / R;
    shear += 4 * r * r * (1 - r * r) * turn * steps; n++;
    cmin = Math.min(cmin, m.state.c[i]); csum += m.state.c[i];
  });
  const lost = s.ridged / (Math.PI * R * R);
  t.diagnostic(`mean shear ${(100 * shear / n).toFixed(0)} %: ${(100 * lost).toFixed(2)} % of the ice area ridged; concentration ${cmin.toFixed(3)}–1, mean ${(csum / n).toFixed(4)}`);
  assert.ok(lost < 0.02, `${100 * lost} % ridged`);
});

test('drift towards the coast: nodes stop in front of it, and the ice piles up to the limit', () => {
  const m = model(() => [-0.2, 0], { maxPile: 5 }), s0 = m.stats();
  run(m, 500);                                             // ten cell widths
  const { x, y, a, V } = m.state, gap = GAP * h * (1 - 1e-9);
  let thickest = 0;
  for (let i = m.outline.no; i < x.length; i++) {
    assert.ok(x[i] > gap && x[i] < L - gap && y[i] > gap && y[i] < L - gap, `node ${i} at ${x[i]}, ${y[i]}`);
    if (a[i] > 0) thickest = Math.max(thickest, V[i] / a[i]);
  }
  assert.ok(thickest > 4 && thickest < 5.5, `up to ${thickest} m thick, limit 5 m`);
  const s = checkBudget(m, s0);
  assert.equal(s.exported.volume, 0);
  assert.ok(Math.abs(s.ridged / (10 * h * (L - h)) - 1) < 0.05, 'ridged: the area that the ice left behind');
});

test('drift from the coast to the open boundary: open water behind, the right amount of ice leaves', t => {
  for (const c of [1, 0.8]) {
    const m = model(() => [0.2, 0], { right: 'open', c }), s0 = m.stats(), D = 10 * h;
    run(m, 500);
    const { x, y, a, mesh } = m.state, s = checkBudget(m, s0), exact = D * (L - h) * c;
    t.diagnostic(`${100 * c} % ice: exported ${(100 * s.exported.area / s0.area).toFixed(2)} % of it (exact: ${(100 * exact / s0.area).toFixed(2)} %), ridged ${(100 * s.ridged / s0.area).toFixed(2)} %`);
    assert.ok(Math.abs(s.exported.area - exact) < 0.25 * h * L * c, `exported ${s.exported.area} m², exact ${exact} m²`);
    assert.ok(s.ridged < 0.005 * s0.area, `ridged ${s.ridged / s0.area}`);
    let pack = 0, area = 0;
    for (let i = m.outline.no; i < x.length; i++) {
      if (x[i] < D - h) assert.equal(a[i], 0, `ice ${(D - x[i]) / 1e3} km behind the ice edge`);
      if (x[i] > D + 3 * h && x[i] < L - 3 * h && Math.abs(y[i] - L / 2) < L / 2 - 3 * h) { pack += a[i]; area += mesh.area[i]; }
    }
    assert.ok(Math.abs(pack / area - c) < 0.01, `concentration in the pack ${pack / area}`);
  }
});

test('nodes at the same place keep their ice', () => {
  const m = model(() => [0, 0], { c: 0.8, maxPile: 1e9, remeshOn: false }), s0 = m.stats(), n = m.state.x.length;
  for (const i of [n - 1, n - 2, n - 9]) { m.state.x[i] = m.state.x[n - 5]; m.state.y[i] = m.state.y[n - 5]; }
  m.step(dt);
  checkBudget(m, s0);
  const { x, a, V, c, h: H, mesh: { area } } = m.state;
  for (let i = m.outline.no; i < x.length; i++) assert.ok(area[i] > 0 && [a, V, c, H].every(k => Number.isFinite(k[i])), `node ${i}: cell ${area[i]} m²`);
});

test('a storm with time steps of two hours, from rest: no node is faster than free drift, or runs into another', t => {
  const f = { windSpeed: 30, windDir: 200, Ca: 2.125e-3, Cw: 6.1625e-3, turn: 20 };
  const speed = Math.sqrt(PHYSICS.rhoAir * f.Ca / (PHYSICS.rhoWater * f.Cw)) * f.windSpeed;
  const m = createNodalModel(meshes.open, { c: new Float64Array(meshes.open.tri.length / 3).fill(0.9), h: new Float64Array(meshes.open.tri.length / 3).fill(0.09) },
    null, free, { h, maxPile: 2 }), s0 = m.stats();
  let closest = Infinity;                                  // interior neighbours, × h
  for (let k = 0; k < 120; k++) {
    m.step(7200, f);                                       // up to 0.22 h
    const { x, y, mesh: { nb } } = m.state;
    for (let i = m.outline.no; i < x.length; i++) for (let q = nb.start[i]; q < nb.start[i + 1]; q++)
      if (nb.list[q] > i) closest = Math.min(closest, Math.hypot(x[i] - x[nb.list[q]], y[i] - y[nb.list[q]]) / h);
    assert.ok(m.stats().vmax < 1.001 * speed, `step ${k}: ${m.stats().vmax} m/s, free drift ${speed} m/s`);
    assert.ok(m.state.mesh.area.every((A, i) => A > 0 || i < m.outline.no), `step ${k}: every node has a cell`);
  }
  t.diagnostic(`closest nodes: ${closest.toFixed(2)} h`);
  assert.ok(closest > 0.1, `nodes only ${closest} h apart`);
  assert.ok(checkBudget(m, s0).exported.area + m.stats().ridged > 0.5 * s0.area, 'the ice has moved');
});

test('ten days on the Arctic: fixed domain, good spacing, conserved ice, and maps like those of the element scheme', t => {
  const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
  const h = 50e3, mesh = generateMesh(buildDomain(makeGrid(J('sic_19980315.json'))), { h });
  const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
  const wind = { windSpeed: 10, windDir: 180, Ca: 1.2e-3, Cw: 5.5e-3 };
  const n = createNodalModel(mesh, ice, mesh.inside, free, { h }), e = createModel(mesh, ice, mesh.inside, free, { h });
  const s0 = n.stats(), { no } = n.outline, x0 = n.state.x.slice(0, no), y0 = n.state.y.slice(0, no);
  for (let k = 0; k < 960; k++) {
    n.step(900, wind); e.step(900, wind, {});
    assert.ok(Math.abs(n.state.mesh.total / n.outline.area - 1) < 1e-12, `step ${k}: domain area`);
  }
  const s = checkBudget(n, s0), { x, y, a, V, mesh: { nb } } = n.state;
  assert.deepEqual([x.slice(0, no), y.slice(0, no)], [x0, y0], 'the outline does not move');

  // speed as in the element scheme (tests/model.test.mjs)
  const speed = Math.sqrt(PHYSICS.rhoAir * wind.Ca / (PHYSICS.rhoWater * wind.Cw)) * wind.windSpeed;
  assert.ok(Math.abs(s.vmax / speed - 1) < 0.05, `max speed ${s.vmax} m/s, ${speed} expected`);

  let edges = 0, short = 0, long = 0, lmin = Infinity;
  for (let i = 0; i < x.length; i++) for (let q = nb.start[i]; q < nb.start[i + 1]; q++) {
    const j = nb.list[q], l = Math.hypot(x[i] - x[j], y[i] - y[j]) / h;
    if (j < i || j < no) continue;
    edges++; if (l > 1.8) long++;
    if (i >= no) { lmin = Math.min(lmin, l); if (l < 0.5) short++; }
  }
  t.diagnostic(`${s.renoding.inserted} nodes added, ${s.renoding.removed} removed; ${short + long} of ${edges} edges outside 0.5–1.8 h, shortest ${lmin.toFixed(2)} h`);
  assert.ok(s.renoding.inserted > 100 && s.renoding.removed > 100);
  assert.ok(short + long < 2e-3 * edges && lmin > 0.4, `${short} short and ${long} long edges of ${edges}, shortest ${lmin} h`);

  // ice area and volume in boxes of 200 km
  const box = 200e3, N = 40, maps = () => [new Float64Array(N * N), new Float64Array(N * N)];
  const put = ([A, W], X, Y, a, v) => { const k = Math.floor(Y / box + N / 2) * N + Math.floor(X / box + N / 2); A[k] += a; W[k] += v; };
  const nodes = maps(), elems = maps(), { state } = e;
  for (let i = no; i < x.length; i++) put(nodes, x[i], y[i], a[i], V[i]);
  for (let k = 0; k < state.c.length; k++) {
    const p = [0, 1, 2].map(q => state.tri[3 * k + q]), A = state.g.area[k];
    put(elems, (state.x[p[0]] + state.x[p[1]] + state.x[p[2]]) / 3, (state.y[p[0]] + state.y[p[1]] + state.y[p[2]]) / 3, state.c[k] * A, state.h[k] * A);
  }
  ['ice area', 'ice volume'].forEach((name, q) => {
    const both = [...nodes[q]].map((v, k) => [v, elems[q][k]]).filter(p => p[0] + p[1] > 0);
    const mean = [0, 1].map(k => both.reduce((s, p) => s + p[k], 0) / both.length);
    const cov = (k, l) => both.reduce((s, p) => s + (p[k] - mean[k]) * (p[l] - mean[l]), 0);
    const r = cov(0, 1) / Math.sqrt(cov(0, 0) * cov(1, 1));
    t.diagnostic(`${name} in ${both.length} boxes of 200 km: correlation of the two schemes ${r.toFixed(3)}, total ${(mean[0] / mean[1]).toFixed(3)} of the element scheme's`);
    assert.ok(r > 0.97, `${name}: correlation ${r}`);
  });
});

test('same interface as the element scheme; free drift only', () => {
  const m = model(() => [0.2, 0]), e = createModel(meshes.closed, { c: new Float64Array(meshes.closed.tri.length / 3), h: new Float64Array(meshes.closed.tri.length / 3) }, meshes.closed.inside, free, { h });
  for (const k of Object.keys(e)) assert.equal(typeof m[k], typeof e[k], k);
  // the worker hands all of these arrays over to the page, each with its own memory
  const arrays = [...['x', 'y', 'u', 'v', 'tri', 'c', 'h'].map(k => m.state[k]), ...Object.values(m.fields())];
  assert.ok(arrays.every(ArrayBuffer.isView));
  assert.equal(new Set(arrays.map(k => k.buffer)).size, arrays.length);
  assert.throws(() => m.setRheology(byId('bbm')), /free drift/);
  assert.throws(() => createNodalModel(meshes.closed, { c: [], h: [] }, null, byId('bbm')), /free drift/);
});
