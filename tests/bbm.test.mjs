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
function one({ exx = 0, eyy = 0, exy = 0, s = [0, 0, 0], c = 1, h = 1, dt = 10, dx = 1e4, res = 0.65 * dx, d0 = 0, pp = p } = {}) {
  const state = bbm.createState(1, pp);
  [state.sxx[0], state.syy[0], state.sxy[0]] = s;
  state.d[0] = d0;
  const F = v => Float64Array.of(v);
  const ctx = { ne: 1, dt, dx, res, p: pp, state, h: F(h), c: F(c), area: F(1e8),
    exx: F(exx), eyy: F(eyy), exy: F(exy), sxx: F(0), syy: F(0), sxy: F(0), work: {} };
  bbm.prepare(ctx);
  bbm.stress(ctx);
  return [ctx.sxx[0], ctx.syy[0], ctx.sxy[0], state.d[0]];
}
const inv = ([sxx, syy, sxy]) => [0.5 * (sxx + syy), Math.sqrt(0.25 * (sxx - syy) ** 2 + sxy ** 2)];
const strong = { ...p, cref: 1e15 };                 // no damage: tests of the viscous part only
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

test('BBM damage: stress outside the Mohr–Coulomb envelope returns onto it', () => {
  const res = 6.5e3, c = cohesion(res);
  for (const s of [[2e4, -1e4, 5e3], [-3e4, 1e4, 2e4], [1e4, 1e4, 0], [-5e4, -5e4, 6e4]]) {
    const [sN0, tau0] = inv(s);
    assert.ok(tau0 > c - p.mu * sN0, 'starts outside');
    const out = one({ s, dt: 1e-6, res, d0: 0.2 });       // tiny dt: σ' ≈ σⁿ
    const [sN, tau] = inv(out);
    close(tau, c - p.mu * sN, 1e-6);
    const dcrit = c / (tau0 + p.mu * sN0);
    close(out[3], 0.2 + (1 - dcrit) * 0.8, 1e-6);          // Eq. 43
    assert.ok(out[3] > 0.2 && out[3] < 1);
  }
});

test('BBM damage: compression beyond N is capped at N', () => {
  const res = 6.5e3, N = p.Nref * Math.sqrt(p.lref / res), s0 = -2 * N;
  const out = one({ s: [s0, s0, 0], dt: 1e-6, res });
  close(inv(out)[0], -N, 1e-6);
});

test('BBM damage over t_d (Ólason 2022) is slower; damage heals at 1/t_h', () => {
  const dx = 1e4, dt = 2, s = [2e4, -1e4, 5e3];
  const fast = one({ s, dt, dx, d0: 0 })[3];
  const slow = one({ s, dt, dx, d0: 0, pp: { ...p, slowDamage: 1 } })[3];
  assert.ok(slow > 0 && slow < fast);
  const cE = Math.sqrt(p.Y / (2 * (1 + p.nu) * 917));
  close(slow / fast, dt * cE / dx, 1e-3);
  // inside the envelope: only healing
  const d = one({ s: [-10, -10, 0], dt: 86400, d0: 0.5 })[3];
  close(d, 0.5 - 1 / p.heal, 1e-9);
  assert.equal(one({ s: [-10, -10, 0], dt: 86400 * 100, d0: 0.5 })[3], 0);
});

test('BBM: sub-steps resolve elastic waves in the smallest stiff element', () => {
  const F = a => Float64Array.from(a), state = bbm.createState(3, p);
  // three elements: 20 km, 5 km (but only 50% ice, so soft), 10 km altitude
  const n = bbm.substeps({ dt: 900, p, ne: 3, alt: F([20e3, 5e3, 10e3]), c: F([1, 0.5, 1]), h: F([1, 0.5, 1]), state });
  const cE = Math.sqrt(p.Y / (917 * (1 - p.nu ** 2)));
  assert.ok(900 / n * cE / 10e3 <= p.courant + 1e-12, 'limited by the 10 km element');
  assert.ok(900 / (n - 1) * cE / 10e3 > p.courant, 'no more sub-steps than needed');
});

test('BBM on the Arctic mesh: stable, damages, drifts, resists convergence, conserves ice', () => {
  const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
  const grid = makeGrid(J('sic_19980315.json'));
  const mesh = generateMesh(buildDomain(grid), { h: 50e3 });
  const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
  const wind = { windSpeed: 10, windDir: 0, Ca: 1.2e-3, Cw: 5.5e-3 };
  const m = createModel(mesh, ice, mesh.inside, bbm, { params: p });
  const fd = createModel(mesh, ice, mesh.inside, byId('freedrift'));
  const v0 = m.stats().volume, a0 = m.stats().area;
  for (let k = 0; k < 192; k++) { m.step(900, wind, p); fd.step(900, wind, {}); }
  const s = m.stats(), F = m.fields(), { c, h } = m.state;
  assert.ok(Number.isFinite(s.vmax) && s.vmax < 1, `max speed ${s.vmax}`);
  assert.ok(Math.abs(s.volume + s.exported.volume - v0) < 1e-9 * v0, 'volume + exported is conserved');
  // stress on or inside the envelope, damage in [0, 1)
  const coh = cohesion(s.res), d = [];
  for (let e = 0; e < c.length; e++) if (c[e] > 0) {
    assert.ok(F.tau[e] <= coh - p.mu * F.sN[e] + 1e-6 * coh, `element ${e} outside the envelope`);
    assert.ok(F.d[e] >= 0 && F.d[e] < 1);
    d.push(F.d[e]);
  }
  d.sort((a, b) => a - b);
  assert.ok(d[d.length >> 1] > 0.1, `wind damages the ice (median damage ${d[d.length >> 1]})`);
  // the pack drifts, but resists convergence: less ice area lost and far less pile-up than free drift
  assert.ok(s.vmean > 0.3 * fd.stats().vmean, `BBM mean drift ${s.vmean} vs free drift ${fd.stats().vmean}`);
  assert.ok(a0 - s.area < a0 - fd.stats().area, 'less convergence than free drift');
  let slab = 0; for (let e = 0; e < c.length; e++) if (c[e] > 0) slab = Math.max(slab, h[e] / c[e]);
  assert.ok(slab < 6, `largest slab thickness ${slab} m`);
});
