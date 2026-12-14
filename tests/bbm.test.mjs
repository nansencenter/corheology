// BBM rheology (stage 5b: elastic and viscous stress, no damage yet).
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
function one({ exx = 0, eyy = 0, exy = 0, s = [0, 0, 0], c = 1, h = 1, dt = 10 } = {}) {
  const state = bbm.createState(1, p);
  [state.sxx[0], state.syy[0], state.sxy[0]] = s;
  const F = v => Float64Array.of(v);
  const ctx = { ne: 1, dt, p, state, h: F(h), c: F(c), area: F(1e8),
    exx: F(exx), eyy: F(eyy), exy: F(exy), sxx: F(0), syy: F(0), sxy: F(0) };
  bbm.stress(ctx);
  return [ctx.sxx[0], ctx.syy[0], ctx.sxy[0]];
}
const close = (a, b, tol = 1e-12) => assert.ok(Math.abs(a - b) <= tol * Math.max(1, Math.abs(b)), `${a} vs ${b}`);

test('BBM: small compression is purely elastic, σ = Δt E K:ε̇ (plane stress)', () => {
  const dt = 10, exx = -1e-7, eyy = -3e-8, exy = 2e-8;
  const s0 = [-100, -200, 50];                       // already slightly compressed: elastic regime
  const [sxx, syy, sxy] = one({ exx, eyy, exy, dt, s: s0 });
  const k = dt * p.Y / (1 - p.nu ** 2);
  assert.ok((sxx + syy) / 2 < 0 && (sxx + syy) / 2 > -p.Pstar, 'stays in the elastic regime');
  close(sxx - s0[0], k * (exx + p.nu * eyy)); close(syy - s0[1], k * (p.nu * exx + eyy));
  close(sxy - s0[2], k * (1 - p.nu) * exy);
});

test('BBM: tension relaxes with time λ0; compression beyond Pmax relaxes towards Pmax', () => {
  const dt = 1e5;
  // divergent regime (σN > 0): P = 0, σ' = λ σ / (λ + Δt)
  const [sxx] = one({ s: [2e4, 2e4, 0], dt });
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
  const [r] = one({ s: [s0, s0, 0], c: A, h: A, dt });
  const lambda = p.lambda0 * Math.exp(-(p.alpha - 1) * p.C * (1 - A));
  close(r, s0 * lambda / (lambda + dt));
});

test('BBM: no stress in open water; stiffness falls with concentration as e^(−C(1−A))', () => {
  assert.deepEqual(one({ exx: -1e-7, c: 0, h: 0 }), [0, 0, 0]);
  // start slightly compressed (elastic regime, no relaxation) and compare stress increments
  const s = [-1, -1, 0];
  const full = one({ exx: -1e-7, s })[0] - s[0], part = one({ exx: -1e-7, c: 0.9, h: 0.9, s })[0] - s[0];
  close(part / full, Math.exp(-p.C * 0.1), 1e-9);
});

test('BBM: sub-steps resolve elastic waves in the smallest stiff element', () => {
  const F = a => Float64Array.from(a), state = bbm.createState(3, p);
  // three elements: 20 km, 5 km (but only 50% ice, so soft), 10 km altitude
  const n = bbm.substeps({ dt: 900, p, ne: 3, alt: F([20e3, 5e3, 10e3]), c: F([1, 0.5, 1]), h: F([1, 0.5, 1]), state });
  const cE = Math.sqrt(p.Y / (917 * (1 - p.nu ** 2)));
  assert.ok(900 / n * cE / 10e3 <= p.courant + 1e-12, 'limited by the 10 km element');
  assert.ok(900 / (n - 1) * cE / 10e3 > p.courant, 'no more sub-steps than needed');
});

test('BBM on the Arctic mesh: stable, resists wind, conserves ice', () => {
  const J = f => JSON.parse(readFileSync(new URL(`../data/${f}`, import.meta.url)));
  const grid = makeGrid(J('sic_19980315.json'));
  const mesh = generateMesh(buildDomain(grid), { h: 50e3 });
  const ice = initialIce(mesh, makeGrid(J('sic_20261101.json')), makeThickness(J('sit_20261101.json')));
  const wind = { windSpeed: 10, windDir: 0, Ca: 1.2e-3, Cw: 5.5e-3 };
  const m = createModel(mesh, ice, mesh.inside, bbm, { params: p });
  const fd = createModel(mesh, ice, mesh.inside, byId('freedrift'));
  const v0 = m.stats().volume;
  for (let k = 0; k < 96; k++) { m.step(900, wind, p); fd.step(900, wind, {}); }
  const s = m.stats(), F = m.fields();
  assert.ok(Number.isFinite(s.vmax) && s.vmax < 1, `max speed ${s.vmax}`);
  assert.ok(s.vmean < 0.7 * fd.stats().vmean, `BBM mean drift ${s.vmean} vs free drift ${fd.stats().vmean}`);
  assert.ok(Math.abs(s.volume + s.exported.volume - v0) < 1e-9 * v0, 'volume + exported is conserved');
  let compressed = 0;
  for (let e = 0; e < F.sN.length; e++) if (F.sN[e] < -1e3) compressed++;
  assert.ok(compressed > 0.1 * F.sN.length, 'wind builds up compressive stress');
});
