// BBM rheology: elastic and viscous stress, ridging, damage and healing.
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
import { byId, paramValues } from '../src/rheology/index.js';

const bbm = byId('bbm');
const p = paramValues(bbm);

// one element, fully covered by 1 m ice, given strain rate and initial stress
// (damage d0; returns the stress, and the new damage as a 4th value)
function one({ exx = 0, eyy = 0, exy = 0, s = [0, 0, 0], c = 1, h = 1, dt = 10, dx = 1e4, res = 0.65 * dx, size = dx, d0 = 0, pp = p } = {}) {
  const state = bbm.createState(1, pp);
  [state.sxx[0], state.syy[0], state.sxy[0]] = s;
  state.d[0] = d0;
  const F = v => Float64Array.of(v);
  const ctx = { ne: 1, dt, dx, res, size: F(size), p: pp, state, h: F(h), c: F(c), area: F(1e8),
    exx: F(exx), eyy: F(eyy), exy: F(exy), sxx: F(0), syy: F(0), sxy: F(0), work: {} };
  bbm.prepare(ctx);
  bbm.stress(ctx);
  return [ctx.sxx[0], ctx.syy[0], ctx.sxy[0], state.d[0]];
}
const inv = ([sxx, syy, sxy]) => [0.5 * (sxx + syy), Math.sqrt(0.25 * (sxx - syy) ** 2 + sxy ** 2)];
const strong = { ...p, cref: 1e15 };                 // no damage: tests of the viscous part only
const instant = { ...p, slowDamage: 0 };             // stress back on the envelope in one sub-step
const cohesion = res => p.cref * Math.sqrt(p.lref / res);   // res: √(mean triangle area)
const close = (a, b, tol = 1e-12) => assert.ok(Math.abs(a - b) <= tol * Math.max(1, Math.abs(b)), `${a} vs ${b}`);

test('BBM: small compression is purely elastic, σ = Δt E K:ε̇ (plane stress)', () => {
  const dt = 10, exx = -1e-7, eyy = -3e-8, exy = 2e-8;
  const s0 = [-100, -200, 50];                       // already slightly compressed: elastic regime
  const [sxx, syy, sxy] = one({ exx, eyy, exy, dt, s: s0 });
  const k = dt * p.Y / (1 - p.nu ** 2);
  assert.ok((sxx + syy) / 2 < 0 && (sxx + syy) / 2 > -p.Pstar, 'stays in the elastic regime');
  close(sxx - s0[0], k * (exx + p.nu * eyy)); close(syy - s0[1], k * (p.nu * exx + eyy));
  close(sxy - s0[2], k * (1 - p.nu) * exy);
  const [sN, tau] = inv([sxx, syy, sxy]);
  assert.ok(tau < cohesion(6.5e3) - p.mu * sN, 'inside the envelope: no damage');
});

test('BBM: tension relaxes with time λ0; compression beyond Pmax relaxes towards Pmax', () => {
  const dt = 1e5;
  // divergent regime (σN > 0): P = 0, σ' = λ σ / (λ + Δt)
  const [sxx] = one({ s: [2e4, 2e4, 0], dt, pp: strong });
  close(sxx, 2e4 * p.lambda0 / (p.lambda0 + dt));
  // elastic regime (−Pmax < σN < 0): P = −1, no relaxation
  close(one({ s: [-5e3, -5e3, 0], dt })[0], -5e3);
  // ridging regime (σN < −Pmax): P = Pmax/σN, relaxes slower than in tension
  const s0 = -4 * p.Pstar, [r] = one({ s: [s0, s0, 0], dt });
  const P = p.Pstar / s0;
  close(r, s0 * p.lambda0 / (p.lambda0 + dt * (1 + P)));
  assert.ok(r > s0 && r < s0 * p.lambda0 / (p.lambda0 + dt));
});

test('BBM: relaxation time falls with concentration as λ0 e^(−(α−1)C(1−A))', () => {
  const dt = 1e4, A = 0.95, s0 = 2e4;                // tension: P = 0, σ' = λ σ / (λ + Δt)
  const [r] = one({ s: [s0, s0, 0], c: A, h: A, dt, pp: strong });
  const lambda = p.lambda0 * Math.exp(-(p.alpha - 1) * p.C * (1 - A));
  close(r, s0 * lambda / (lambda + dt));
});

test('BBM: no stress in open water; stiffness falls with concentration as e^(−C(1−A))', () => {
  assert.deepEqual(one({ exx: -1e-7, c: 0, h: 0 }).slice(0, 3), [0, 0, 0]);
  // start slightly compressed (elastic regime, no relaxation) and compare stress increments
  const s = [-1, -1, 0];
  const full = one({ exx: -1e-7, s })[0] - s[0], part = one({ exx: -1e-7, c: 0.9, h: 0.9, s })[0] - s[0];
  close(part / full, Math.exp(-p.C * 0.1), 1e-9);
});

test('BBM in two parts, for the edges and the cells of the nodal scheme: the same as stress() where all of them are alike', () => {
  const F = v => Float64Array.of(v), seen = { broken: 0, whole: 0, held: 0 }, strain = { exx: -2e-6, eyy: 1e-6, exy: 1.5e-6 };
  // in tension, elastic, ridging; the last four outside the envelope
  const start = [[0, 0, 0], [-5e3, -4e3, 0], [-3e4, -3e4, 1e3], [2e4, -1e4, 5e3], [-3e4, 1e4, 2e4], [1e4, 1e4, 0], [-5e4, -5e4, 6e4]];
  const other = [-20, 0, 35].flatMap(gamma => [p, instant].map(q => ({ ...q, gamma })));
  for (const pp of [p, instant, strong, { ...p, alpha: 4 }, ...other]) for (const s of start) for (const [c, d0] of [[1, 0], [0.95, 0.4], [0.9, 0.99], [0.05, 0.2]]) {
    const want = one({ ...strain, s, c, h: c, d0, dt: 4, pp }), state = { sxx: F(s[0]), syy: F(s[1]), sxy: F(s[2]) };
    const ice = { q: F(NaN), Pmax: F(NaN) }, rates = { exx: F(strain.exx), eyy: F(strain.eyy), exy: F(strain.exy) };
    const cell = { ne: 1, dt: 900, res: 6.5e3, size: F(1e4), p: pp, state: { d: F(d0) }, h: F(c), c: F(c), work: {}, ice, keep: F(NaN), held: F(NaN), ...state };
    bbm.prepare(cell);
    bbm.edgeStress({ ne: 1, dt: 4, p: pp, state, ice, ...rates });
    cell.dt = 4;
    bbm.cellDamage(cell);
    [state.sxx, state.syy, state.sxy].forEach((v, k) => close(v[0] * cell.keep[0] + (k < 2 ? cell.held[0] : 0), want[k]));
    assert.equal(cell.state.d[0], want[3]);
    close(ice.q[0], c > 0.1 ? (1 - want[3]) * Math.exp(-pp.C * (1 - c)) : 0);
    seen[cell.keep[0] < 1 ? 'broken' : 'whole']++;
    if (cell.held[0] !== 0) seen.held++;
    assert.ok(cell.held[0] === 0 || (pp.gamma > -90 && cell.held[0] < 0 && cell.keep[0] < 1), 'only pressure is added, and only to ice that breaks');
  }
  assert.ok(seen.broken > 15 && seen.whole > 15 && seen.held > 5, `${seen.broken} broke, ${seen.held} of them kept or gained pressure, ${seen.whole} did not break`);
  assert.deepEqual(Object.keys(bbm.ice), ['q', 'Pmax'], 'what the edges get from their cells');
});

test('BBM damage at once (slowDamage = 0): stress outside the envelope returns onto it', () => {
  const res = 6.5e3, c = cohesion(res);
  for (const s of [[2e4, -1e4, 5e3], [-3e4, 1e4, 2e4], [1e4, 1e4, 0], [-5e4, -5e4, 6e4]]) {
    const [sN0, tau0] = inv(s);
    assert.ok(tau0 > c - p.mu * sN0, 'starts outside');
    const out = one({ s, dt: 1e-6, res, d0: 0.2, pp: instant });   // tiny dt: σ' ≈ σⁿ
    const [sN, tau] = inv(out);
    close(tau, c - p.mu * sN, 1e-6);
    const dcrit = c / (tau0 + p.mu * sN0);
    close(out[3], 0.2 + (1 - dcrit) * 0.8, 1e-6);          // Eq. 43
    assert.ok(out[3] > 0.2 && out[3] < 1);
  }
});

test('BBM damage: compression beyond N is capped at N', () => {
  const res = 6.5e3, N = p.Nref * Math.sqrt(p.lref / res), s0 = -2 * N;
  const out = one({ s: [s0, s0, 0], dt: 1e-6, res, pp: instant });
  close(inv(out)[0], -N, 1e-6);
});

const tan = degrees => Math.tan(degrees * Math.PI / 180);

test('BBM, direction γ of the stress release: along a line at γ from the axis of the shear stress, onto the envelope', () => {
  const res = 6.5e3, c = cohesion(res), seen = { line: 0, zero: 0 };
  for (const gamma of [-50, -20, 0, 20, 50, 75]) for (const s of [[-3e4, 1e4, 2e4], [-5e4, -5e4, 6e4], [-4.1e4, 4e4, 0], [-6e4, -1e4, 5e4], [2e4, -1e4, 5e3], [1e4, 1e4, 1e3]]) {
    const pp = { ...instant, gamma }, [sN0, tau0] = inv(s), out = one({ s, dt: 1e-6, res, d0: 0.2, pp }), [sN, tau] = inv(out);
    assert.ok(tau0 > c - p.mu * sN0, 'starts outside');
    if (sN0 >= tau0 * tan(gamma)) { assert.deepEqual(out, one({ s, dt: 1e-6, res, d0: 0.2, pp: instant })); seen.zero++; continue; }   // towards zero
    seen.line++;
    close(tau, c - p.mu * sN, 1e-6);
    close((sN - sN0) / tau0, tan(gamma) * (tau - tau0) / tau0, 1e-6);
    close((out[0] - out[1]) / tau, (s[0] - s[1]) / tau0, 1e-6);       // the shear stress keeps its direction
    close(out[2] / tau, s[2] / tau0, 1e-6);
    close(out[3], 0.2 + (1 - tau / tau0) * 0.8, 1e-6);
  }
  assert.ok(seen.line > 15 && seen.zero > 5, JSON.stringify(seen));
});

test('BBM, direction γ: towards zero by default, for steep γ, inside the envelope and beyond N; no jump between the two directions', () => {
  const res = 6.5e3, N = 2e4, weak = { Nref: N / Math.sqrt(p.lref / res) }, stresses = [[-3e4, 1e4, 2e4], [-5e4, -5e4, 6e4], [2e4, -1e4, 5e3], [-5e3, -4e3, 0]];
  assert.equal(p.gamma, -90);
  for (const s of stresses) assert.deepEqual(one({ s, res, pp: { ...p, gamma: -56 } }), one({ s, res }));   // −arctan(1/μ) = −55°
  for (const s of [[-5e3, -4e3, 0], [-3e4, -3e4, 1e3], [-5e4, -1e4, 2e4]]) assert.deepEqual(one({ s, res, pp: { ...instant, ...weak, gamma: 30 } }), one({ s, res, pp: { ...instant, ...weak } }));
  // stress on the line σN = τ tan γ
  for (const gamma of [-40, 0, 30]) {
    const sN = 4e4 * tan(gamma), out = [-1, 1].map(side => one({ s: [sN + 4e4, sN - 4e4, 0], dt: 1e-6, res, d0: 0.2, pp: { ...instant, gamma: gamma + 1e-7 * side } }));
    out[0].forEach((v, k) => close(v, out[1][k], 1e-6));
  }
});

test('BBM, direction γ with damage over t_d: one sub-step goes (1 − d_crit) Δt/t_d of the way', () => {
  const res = 6.5e3, size = 9e3, dt = 2, s = [-3e4, 1e4, 2e4], d0 = 0.3, out = one({ s, dt, res, size, d0, pp: strong }), [sN, tau] = inv(out);
  const w = dt * Math.sqrt(p.Y * (1 - d0) / (2 * (1 + p.nu) * 917)) / size;
  for (const gamma of [-10, 0, 35]) {
    const t = tan(gamma), dcrit = (cohesion(res) + p.mu * (tau * t - sN)) / (tau * (1 + p.mu * t)), end = sN - tau * t;
    assert.ok(end < 0 && dcrit > 0 && dcrit < 1 && w > 0.01 && w < 1);
    const got = one({ s, dt, res, size, d0, pp: { ...p, gamma } });
    close(got[3], d0 + (1 - dcrit) * (1 - d0) * w - dt / (p.heal * 86400), 1e-9);
    [end, end, 0].forEach((m, i) => close(got[i], m + (out[i] - m) * (1 - (1 - dcrit) * w), 1e-9));
  }
});

test('BBM damage over t_d (default, as the neXtSIM code): Δd = (1 − d)(1 − d_crit) Δt/t_d', () => {
  const res = 6.5e3, size = 9e3, dt = 2, s = [2e4, -1e4, 5e3], d0 = 0.3;
  const out = one({ s, dt, res, size, d0, pp: strong });          // σ' without damage
  const [sN1, tau1] = inv(out);
  const dcrit = cohesion(res) / (tau1 + p.mu * sN1);
  assert.ok(dcrit > 0 && dcrit < 1, 'outside the envelope');
  const E = p.Y * (1 - d0);
  const w = dt * Math.sqrt(E / (2 * (1 + p.nu) * 917)) / size;     // Δt / t_d, t_d = Δx / c_s
  assert.ok(w > 0.01 && w < 1);
  const got = one({ s, dt, res, size, d0 });
  close(got[3], d0 + (1 - dcrit) * (1 - d0) * w - dt / (p.heal * 86400), 1e-9);
  for (let i = 0; i < 3; i++) close(got[i], out[i] * (1 - (1 - dcrit) * w), 1e-9);
  // smaller triangles damage faster
  assert.ok(one({ s, dt, res, size: size / 2, d0 })[3] > got[3]);
});

test('BBM damage over t_d: the stress approaches the envelope over several sub-steps, from outside', () => {
  const res = 6.5e3, size = 1e4, dt = 3, c = cohesion(res);
  let s = [2e4, -1e4, 5e3], d = 0, prev = Infinity, k = 0;
  for (; k < 200 && prev > 1e-3 * c; k++) {
    const out = one({ s, dt, res, size, d0: d });
    s = out.slice(0, 3); d = out[3];
    const [sN, tau] = inv(s), excess = tau - (c - p.mu * sN);
    assert.ok(excess < prev, `sub-step ${k}: the excess ${excess} grows`);
    if (k === 0) assert.ok(excess > 0.5 * c, 'still well outside after one sub-step');
    prev = excess;
  }
  // near the envelope the excess falls by a factor of about 1 − Δt/t_d per
  // sub-step, so the stress approaches it from outside without reaching it
  // (here the viscous relaxation in tension finally takes it inside, after
  // about 80 sub-steps)
  assert.ok(prev <= 1e-3 * c && k > 20, `within 0.1% of the cohesion after ${k} sub-steps (excess ${prev})`);
});

test('BBM healing: d falls at e^(−C(1−A)) / t_h, slower in lower concentration', () => {
  const d1 = one({ s: [-10, -10, 0], dt: 86400, d0: 0.5 })[3];
  close(d1, 0.5 - 1 / p.heal, 1e-9);
  const A = 0.95, d2 = one({ s: [-10, -10, 0], c: A, h: A, dt: 86400, d0: 0.5 })[3];
  close(d2, 0.5 - Math.exp(-p.C * (1 - A)) / p.heal, 1e-9);
  assert.equal(one({ s: [-10, -10, 0], dt: 86400 * 100, d0: 0.5 })[3], 0);
});

test('BBM: no stress and no damage where c ≤ 0.1', () => {
  assert.deepEqual(one({ exx: -1e-6, s: [-1e3, -1e3, 0], c: 0.1, h: 0.1, d0: 0.5 }), [0, 0, 0, 0]);
  const [sxx, , , d] = one({ exx: -1e-6, s: [-1e3, -1e3, 0], c: 0.11, h: 0.11, d0: 0.5 });
  assert.ok(sxx < 0 && d > 0.4);
});

test('BBM: the ridging threshold Pmax uses the effective thickness (as the neXtSIM code)', () => {
  const A = 0.98, h = 1.96, dt = 1e4;                // slab thickness 2 m
  const conc = Math.exp(-p.C * (1 - A)), Pmax = p.Pstar * h ** p.n * conc;
  const s0 = -4 * Pmax, [r] = one({ s: [s0, s0, 0], c: A, h, dt });
  const lambda = p.lambda0 * conc ** (p.alpha - 1);
  close(r, s0 * lambda / (lambda + dt * (1 + Pmax / s0)), 1e-9);
  const slab = p.Pstar * (h / A) ** p.n * conc;      // the paper's slab thickness would give
  assert.ok(Math.abs(r - s0 * lambda / (lambda + dt * (1 + slab / s0))) > 1e-6 * Math.abs(r));
});

test('BBM: a fixed number of sub-steps by default (200)', () => {
  const F = a => Float64Array.from(a), state = bbm.createState(1, p);
  assert.equal(bbm.substeps({ dt: 900, p, ne: 1, alt: F([1e3]), c: F([1]), h: F([1]), hm: F([1]), state }), 200);
});

test('BBM, automatic sub-steps: elastic waves resolved in the smallest stiff element', () => {
  const p = { ...paramValues(bbm), nsub: 0 };
  const F = a => Float64Array.from(a), state = bbm.createState(3, p);
  // three elements: 20 km, 5 km (but only 50% ice, so soft), 10 km altitude
  const n = bbm.substeps({ dt: 900, p, ne: 3, alt: F([20e3, 5e3, 10e3]), c: F([1, 0.5, 1]), h: F([1, 0.5, 1]),
    hm: F([1, 1, 1]), state });
  const cE = Math.sqrt(p.Y / (917 * (1 - p.nu ** 2)));
  assert.ok(900 / n * cE / 10e3 <= p.courant + 1e-12, 'limited by the 10 km element');
  assert.ok(900 / (n - 1) * cE / 10e3 > p.courant, 'no more sub-steps than needed');
});

test('BBM, automatic sub-steps: ice next to much lighter nodes needs more', () => {
  const p = { ...paramValues(bbm), nsub: 0 };
  const F = a => Float64Array.from(a), state = bbm.createState(1, p);
  const at = hm => bbm.substeps({ dt: 900, p, ne: 1, alt: F([10e3]), c: F([1]), h: F([2]), hm: F([hm]), state });
  assert.ok(at(0.5) > 1.9 * at(2), `${at(0.5)} vs ${at(2)}`);   // c_E ∝ √(h / h_m)
});

test('BBM on the Arctic mesh: stable, damages, drifts, resists convergence, conserves ice', () => {
  const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
  const grid = makeGrid(J('sic_19980315.json'));
  const mesh = generateMesh(buildDomain(grid), { h: 50e3 });
  const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
  const wind = { windSpeed: 10, windDir: 0, Ca: 2.125e-3, Cw: 6.1625e-3, turn: 20 };   // the app's defaults
  const m = createModel(mesh, ice, mesh.inside, bbm, { params: p });
  const fd = createModel(mesh, ice, mesh.inside, byId('freedrift'));
  const v0 = m.stats().volume, a0 = m.stats().area;
  for (let k = 0; k < 192; k++) { m.step(900, wind, p); fd.step(900, wind, {}); }
  const s = m.stats(), F = m.fields(), { c, h } = m.state;
  assert.ok(Number.isFinite(s.vmax) && s.vmax < 1, `max speed ${s.vmax}`);
  assert.ok(Math.abs(s.volume + s.exported.volume - v0) < 1e-9 * v0, 'volume + exported is conserved');
  // damage in [0, 1); with damage over t_d the stress may lie outside the
  // envelope for a few sub-steps, but most of it is on or inside, and the
  // excess is bounded (about 1 cohesion at most here)
  const coh = cohesion(s.res), d = [], excess = [];
  for (let e = 0; e < c.length; e++) if (c[e] > 0.1) {
    excess.push((F.tau[e] - (coh - p.mu * F.sN[e])) / coh);
    assert.ok(F.d[e] >= 0 && F.d[e] < 1);
    d.push(F.d[e]);
  }
  excess.sort((a, b) => a - b);
  assert.ok(excess[Math.floor(0.7 * excess.length)] <= 1e-6, '70% on or inside the envelope');
  assert.ok(excess[Math.floor(0.99 * excess.length)] < 1.5, `99th percentile of the excess ${excess[Math.floor(0.99 * excess.length)]}`);
  assert.ok(excess.at(-1) < 5, `largest excess ${excess.at(-1)} × cohesion`);
  d.sort((a, b) => a - b);
  assert.ok(d[d.length >> 1] > 0.1, `wind damages the ice (median damage ${d[d.length >> 1]})`);
  // the pack drifts, but resists convergence: less ice area lost and far less pile-up than free drift
  assert.ok(s.vmean > 0.3 * fd.stats().vmean, `BBM mean drift ${s.vmean} vs free drift ${fd.stats().vmean}`);
  assert.ok(a0 - s.area < a0 - fd.stats().area, 'less convergence than free drift');
  let slab = 0; for (let e = 0; e < c.length; e++) if (c[e] > 0) slab = Math.max(slab, h[e] / c[e]);
  assert.ok(slab < 6, `largest slab thickness ${slab} m`);
});
