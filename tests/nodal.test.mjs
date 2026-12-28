// The nodal scheme (src/model/nodal.js) in free drift. Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { makeThickness } from '../src/geo/field.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh } from '../src/mesh/generate.js';
import { GAP } from '../src/mesh/outline.js';
import { triangulate } from '../src/mesh/voronoi.js';
import { WATER } from '../src/mesh/renode.js';
import { initialIce } from '../src/model/init.js';
import { createModel } from '../src/model/model.js';
import { createNodalModel } from '../src/model/nodal.js';
import { PHYSICS } from '../src/physics/momentum.js';
import { byId } from '../src/rheology/index.js';

const free = byId('freedrift');

// Tests with a given flow: a square, 30 cells wide, all closed but for the right side
const h = 20e3, L = 30 * h, dt = 2000;
const square = (right, w = L) => ({ rings: [{ pts: [[0, 0], [w, 0], [w, w], [0, w]], type: ['closed', right, 'closed', 'closed'], sharp: true }] });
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
const run = (m, steps, forcing) => {
  for (let k = 0; k < steps; k++) { m.step(dt, forcing); assert.ok(m.state.mesh.kept, `step ${k}: the triangulation is kept`); }
  return m;
};

// a flow that turns the ice around (X, X), by the angle a(r) per step at the distance r
const turning = (X, a) => (x, y) => {
  const px = x - X, py = y - X, t = a(Math.hypot(px, py)), c = Math.cos(t) - 1, s = Math.sin(t);
  return [(px * c - py * s) / dt, (px * s + py * c) / dt];
};
// angle for the same shear, `shear` per step, everywhere between the radii r0 and r1;
// inside r0 the ice turns as one piece, outside r1 it does not move
const ring = (r0, r1, shear) => r => (r > r1 ? 0 : shear * Math.log(r1 / Math.max(r, r0)));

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
  const R = 0.4 * L, m = model(turning(L / 2, r => (r > R ? 0 : 0.01)), { c: 0.8 });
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

test('nodes with less than 5 % ice become open water, and their neighbours get the ice', t => {
  // compact ice inside a wide rim of loose ice, in a flow that opens it
  const k = 0.002 / dt, from = (x, y) => Math.hypot(x - L / 2, y - L / 2) / h;
  const m = model((x, y) => [k * (x - L / 2), k * (y - L / 2)], { remeshOn: false, c: (x, y) => (from(x, y) < 5 ? 1 : from(x, y) < 9 ? 0.06 : 0) });
  const icy = () => m.state.a.reduce((n, a) => n + (a > 0), 0), s0 = m.stats(), n0 = icy();
  assert.ok(m.state.c.every(c => c === 0 || c >= 0.05), 'none has less at the start');
  run(m, 80);                                              // 0.06 becomes 0.044
  const { a, c, mesh: { nb } } = m.state;
  let left = 0;
  c.forEach((v, i) => {
    if (!(v > 0 && v < 0.05)) return;
    left++;
    assert.ok(nb.list.subarray(nb.start[i], nb.start[i + 1]).every(j => c[j] < 0.05), `node ${i}: a neighbour could take its ice`);
  });
  t.diagnostic(`${n0 - icy()} of ${n0} nodes became open water; ${left} keep less than 5 %, because no neighbour holds more`);
  assert.ok(n0 - icy() > 20);
  checkBudget(m, s0);

  // two neighbours with less, alone in the open water: they keep it
  const w = model(() => [0.1, 0], { c: 0 }), { no } = w.outline, { nb: { start, list }, area } = w.state.mesh;
  const one = w.state.x.findIndex((x, i) => i >= no && from(x, w.state.y[i]) < 1);
  const pair = [one, list.subarray(start[one], start[one + 1]).find(j => j >= no)], ice = pair.map(i => 0.03 * area[i]);
  pair.forEach((i, q) => { w.state.a[i] = w.state.V[i] = ice[q]; });
  run(w, 20);
  assert.deepEqual([...w.state.a].filter(v => v > 0).sort(), ice.sort());
});

test('strain rate for the map: the ice opens and closes as the divergence says', t => {
  const k = 4 * Math.PI / L, U = 1e-3 / (k * dt);          // waves that open or close the ice by up to 0.2 % per step
  const m = model((x, y) => [U * Math.sin(k * x), U * Math.sin(k * (x + y))], { c: 0.5, remeshOn: false }), before = m.state.c.slice();
  m.step(dt);
  const { x, y, c } = m.state, { div, shear } = m.fields();
  let most = 0, worst = 0, off = 0, all = 0;
  inner(m, 0.4 * L, i => {
    const opened = 1 - c[i] / before[i], ux = U * k * Math.cos(k * x[i]), vx = U * k * Math.cos(k * (x[i] + y[i]));
    most = Math.max(most, Math.abs(opened)); worst = Math.max(worst, Math.abs(opened - div[i] * dt));
    const exact = Math.hypot(ux - vx, vx);                 // here ∂v/∂y = ∂v/∂x and ∂u/∂y = 0
    off += (shear[i] - exact) ** 2; all += exact ** 2;
  });
  const error = Math.sqrt(off / all);
  t.diagnostic(`opens by up to ${(100 * most).toFixed(2)} %, off by ${(100 * worst).toFixed(4)} %; shear off by ${(100 * error).toFixed(1)} %`);
  assert.ok(most > 1.5e-3 && worst < 2e-3 * most, `the ice opens by up to ${most}, off by ${worst}`);
  assert.ok(error < 0.1, `shear off by ${error}`);
  for (const f of [div, shear]) assert.ok(f.length === x.length && f.slice(0, m.outline.no).every(v => v === 0), 'none on the outline');
});

test('ice that drifts as one piece does not deform, not even at its edge or at the open boundary', () => {
  const m = run(model(() => [0.2, 0.1], { right: 'open', c: (x, y) => (Math.hypot(x - L + 6 * h, y - L / 2) < 8 * h ? 1 : 0) }), 100);
  assert.ok(m.stats().exported.area > 0, 'ice leaves the domain');
  const { a, mesh: { nb } } = m.state, { div, shear } = m.fields();
  let edge = 0;
  for (let i = m.outline.no; i < a.length; i++) {
    assert.ok(Math.abs(div[i]) * dt < 1e-12 && shear[i] * dt < 1e-12, `node ${i}, ice ${a[i]} m²: ${div[i]}, ${shear[i]} 1/s`);
    if (a[i] > 0 && nb.list.subarray(nb.start[i], nb.start[i + 1]).some(j => a[j] === 0)) edge++;
  }
  assert.ok(edge > 40, `${edge} cells at the ice edge`);
});

test('ice that drifts away from a coast opens there: the coast is a wall at rest', () => {
  const m = run(model(() => [0.2, 0]), 1), { x, y } = m.state, { div } = m.fields();
  let row = 0;
  for (let i = m.outline.no; i < x.length; i++) if (x[i] < h && Math.abs(y[i] - L / 2) < 10 * h) {
    row++; assert.ok(div[i] > 0.4 * 0.2 / h, `node ${i}, ${x[i] / 1e3} km from the coast: ${div[i]} 1/s`);
  }
  assert.ok(row > 15, `${row} cells along the coast`);
});

// Where nodes slide past each other their cells change, but the ice does not: cells
// exchange ice (mesh/exchange.js). Without that, 1.15 % of the ice would ridge here, and
// the strength factor would be 0.78. A little remains: the velocity is linear in each
// triangle, so a curved flow opens and closes the triangles a bit.
test('shear without convergence ridges hardly any ice', t => {
  const R = 0.4 * L, turn = 0.004;                         // a vortex: angle per step at its centre
  const m = model(turning(L / 2, r => (r < R ? turn * (1 - (r / R) ** 2) ** 2 : 0)));
  const s0 = m.stats(), steps = 100;
  run(m, steps);
  const s = checkBudget(m, s0);
  // the shear r · d(angle)/dr, mean over the disc
  let shear = 0, n = 0, cmin = 1, strength = 0;            // strength: BBM's factor exp(−30 (1 − c))
  inner(m, R, i => {
    const r = Math.hypot(m.state.x[i] - L / 2, m.state.y[i] - L / 2) / R;
    shear += 4 * r * r * (1 - r * r) * turn * steps; n++;
    cmin = Math.min(cmin, m.state.c[i]); strength += Math.exp(-30 * (1 - m.state.c[i]));
  });
  const lost = s.ridged / (Math.PI * R * R);
  t.diagnostic(`mean shear ${(100 * shear / n).toFixed(0)} %: ${(100 * lost).toFixed(2)} % of the ice area ridged; concentration ${cmin.toFixed(3)}–1, mean strength factor ${(strength / n).toFixed(3)}`);
  assert.ok(lost < 0.0015, `${100 * lost} % ridged`);
  assert.ok(cmin > 0.98 && strength / n > 0.95, `concentration from ${cmin}, strength factor ${strength / n}`);
});

test('a sheared ice edge stays sharp, and little ice ridges there', t => {
  const m = model(turning(L / 2, ring(4 * h, 13 * h, 0.01)), { c: (x, y) => (Math.hypot(x - L / 2, y - L / 2) < 8 * h ? 1 : 0), remeshOn: false });
  const s0 = m.stats(), water = m.state.a.map(a => (a > 0 ? 0 : 1));
  run(m, 100);                                             // 100 % shear
  assert.ok(m.state.a.every((a, i) => a > 0 !== water[i] > 0), 'open water stays open water');
  const lost = checkBudget(m, s0).ridged / s0.area;
  t.diagnostic(`${(100 * lost).toFixed(2)} % of the ice area ridged`);
  assert.ok(lost < 0.007, `${100 * lost} % ridged`);       // 3.2 % without exchange
});

test('shear blurs the ice only a little', t => {
  const L = 60 * h, wave = 6 * h, r0 = 7 * h;              // rings of thick and thin ice
  const thick = r => Math.cos(2 * Math.PI * (r - r0) / wave), mesh = generateMesh(square('closed', L), { h }), { x, y, tri } = mesh;
  const H = Float64Array.from({ length: tri.length / 3 }, (_, e) => {
    const [i, j, k] = tri.subarray(3 * e, 3 * e + 3);
    return 1 + 0.5 * thick(Math.hypot((x[i] + x[j] + x[k]) / 3 - L / 2, (y[i] + y[j] + y[k]) / 3 - L / 2));
  });
  const m = createNodalModel(mesh, { c: H.map(() => 0.9), h: H }, null, free, { h, flow: turning(L / 2, ring(r0, 27 * h, 0.01)) });
  const amplitude = () => {                                // over two waves
    const { x, y, V, mesh: { area } } = m.state;
    let p = 0, q = 0;
    for (let i = m.outline.no; i < x.length; i++) {
      const r = Math.hypot(x[i] - L / 2, y[i] - L / 2);
      if (r > r0 + wave && r < r0 + 3 * wave) { p += (V[i] - area[i]) * thick(r); q += area[i] * thick(r) ** 2; }
    }
    return p / q;
  };
  const before = amplitude();
  run(m, 100);                                             // 100 % shear
  const left = amplitude() / before, blur = Math.sqrt(-2 * Math.log(left)) * wave / (2 * Math.PI) / h;
  t.diagnostic(`${(100 * left).toFixed(1)} % of the amplitude left: smoothed over ${blur.toFixed(2)} cell widths`);
  assert.ok(left > 0.96 && left < 1, `${100 * left} % left`);
});

test('compact ice that slides along the coast stays nearly compact', t => {
  const R = 15 * h, pts = Array.from({ length: 94 }, (_, i) => [R * Math.cos(2 * Math.PI * i / 94), R * Math.sin(2 * Math.PI * i / 94)]);
  const mesh = generateMesh({ rings: [{ pts, type: pts.map(() => 'closed'), sharp: true }] }, { h }), one = new Float64Array(mesh.tri.length / 3).fill(1);
  // all ice turns as one piece, by 0.05 cells per step along the coast
  const m = createNodalModel(mesh, { c: one, h: one }, null, free, { h, flow: turning(0, () => 0.05 * h / R) }), s0 = m.stats();
  run(m, 100);                                             // five cells
  const { x, y, c } = m.state;
  let row = 0, n = 0;
  for (let i = m.outline.no; i < x.length; i++) {
    const r = Math.hypot(x[i], y[i]);
    if (r > R - h) { row += c[i]; n++; } else if (r < R - 4 * h) assert.ok(c[i] > 1 - 1e-6, `node ${i}, ${(R - r) / h} h from the coast: ${c[i]}`);
  }
  const lost = checkBudget(m, s0).ridged / s0.area;
  t.diagnostic(`concentration ${(row / n).toFixed(3)} in the ${n} cells along the coast; ${(100 * lost).toFixed(2)} % of the ice area ridged`);
  assert.ok(row / n > 0.95 && lost < 0.006, `concentration ${row / n}, ${100 * lost} % ridged`);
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

test('a storm that moves nodes by almost a cell per step does not pile ice up', t => {
  const mesh = { ...meshes.open, x: meshes.open.x.map(v => v / 4), y: meshes.open.y.map(v => v / 4) }, ice = new Float64Array(mesh.tri.length / 3).fill(0.9);
  const m = createNodalModel(mesh, { c: ice, h: ice }, null, free, { h: h / 4, maxPile: 20 }), s0 = m.stats();
  let thickest = 0;
  for (let k = 0; k < 60; k++) {
    m.step(7200, { windSpeed: 30, windDir: 180, Ca: 2.125e-3, Cw: 6.1625e-3, turn: 20 });
    m.state.a.forEach((a, i) => { if (a > 0) thickest = Math.max(thickest, m.state.V[i] / a); });
  }
  checkBudget(m, s0);
  t.diagnostic(`up to ${thickest.toFixed(1)} m thick, limit 20 m`);
  assert.ok(thickest < 22, `${thickest} m`);               // 60 m if triangles that turn over exchange ice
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
    const { x, y, mesh: { total, area, kept } } = n.state;
    assert.ok(Math.abs(total / n.outline.area - 1) < 1e-12, `step ${k}: domain area`);
    assert.ok(kept, `step ${k}: the triangulation is kept`);
    if (k % 10) continue;
    const anew = triangulate(x, y, n.outline).area;
    assert.ok(area.every((A, i) => Math.abs(A - anew[i]) < 1e-9 * h * h), `step ${k}: cells as in a new triangulation`);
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
