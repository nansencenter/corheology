// BBM: Brittle Bingham–Maxwell rheology, as in neXtSIM v2.
//
// Equations follow Ólason et al. (2026), GMD 19, 6467–6496, Sect. 3.3
// (numbers below are that paper's), with parameter values from
// Ólason et al. (2022), JAMES 14, e2021MS002685.
//
// Notation (as in the whole model; see model.js):
//   c          concentration A, 0..1
//   h          effective thickness, m (ice volume per unit area)
//   hs = h/c   slab thickness, m: the paper's h in ∇·(σ h) and in Pmax
//   σ          vertically averaged stress, Pa (negative = compression)
//   ε̇          strain rate, 1/s;  ε̇12 = ½(∂u/∂y + ∂v/∂x)
//   d          damage, 0 ≤ d < 1
//
// Constitutive equation (37), with damage held fixed within a sub-step:
//   dσ/dt = E K:ε̇ − σ/λ (1 + P)
//   E  = Y (1 − d) e^(−C(1−A))       elasticity; Eq. (35) times the
//                                    concentration factor of Ólason et al. (2022)
//   λ  = η / E = λ0 (1 − d)^(α−1) e^(−(α−1)C(1−A))   viscous relaxation time,
//        from η = η0 (1 − d)^α e^(−αC(1−A)) and E (Ólason et al., 2022,
//        Eqs. 9, 10; the text after their Eq. 20 omits the concentration factor)
//   K:ε̇ = 1/(1−ν²) [ε̇11 + ν ε̇22,  ν ε̇11 + ε̇22,  (1−ν) ε̇12]     plane stress (38)
//   P  = Pmax/σN   if σN < −Pmax     ridging: visco-elastic, stress relaxes
//                                    towards Pmax                         (39)
//      = −1        if −Pmax ≤ σN < 0 purely elastic
//      =  0        if σN ≥ 0         divergence: visco-elastic
//   Pmax = P* (hs / h0)^n e^(−C(1−A)),  h0 = 1 m                        (40)
//   σN = (σ11 + σ22)/2,  τ = √(¼(σ11 − σ22)² + σ12²)                (33, 34)
//
// Time stepping, semi-implicit in the relaxation term (42):
//   σ' = λ (Δt E K:ε̇ + σⁿ) / (λ + Δt (1 + P)),   P from σⁿ
//
// Stage 5b: damage is not updated yet (d stays 0); the Mohr–Coulomb damage
// step, Eqs. (43)–(45), comes in stage 5c.
//
// The stress equation is explicit in the strain rate, so it is stepped with
// sub-steps short enough for elastic waves to cross at most `courant` of the
// smallest triangle altitude per sub-step. In an element the wave speed is
// c_E = √(E (h/c) / (ρ max(h, H_FLOOR) (1 − ν²))): stress acts on the slab
// thickness h/c while the mass is ρ h (with the model's mass floor).
// Squeezed triangles therefore get more sub-steps.

import { PHYSICS, H_FLOOR } from '../physics/momentum.js';

export default {
  id: 'bbm',
  name: 'BBM (Brittle Bingham–Maxwell)',
  description: 'Elasto-visco-brittle rheology of neXtSIM v2. Stage 5b: elastic and viscous '
    + 'stress with resistance to ridging; damage is not updated yet.',
  reference: 'Ólason et al. (2022), JAMES, doi:10.1029/2021MS002685; Ólason et al. (2026), GMD, doi:10.5194/gmd-19-6467-2026',

  params: {
    Y: { value: 5.96e8, min: 1e6, max: 1e10, step: 1e7, unit: 'Pa', label: 'Young modulus Y' },
    nu: { value: 1 / 3, min: 0, max: 0.49, step: 0.01, label: 'Poisson ratio ν' },
    lambda0: { value: 1e7, min: 1e3, max: 1e9, step: 1e6, unit: 's', label: 'Undamaged relaxation time λ0' },
    alpha: { value: 5, min: 1, max: 10, step: 0.5, label: 'Damage exponent of viscosity α' },
    C: { value: 20, min: 0, max: 50, step: 1, label: 'Concentration exponent C' },
    Pstar: { value: 1e4, min: 0, max: 1e6, step: 1e3, unit: 'Pa', label: 'Ridging strength P*' },
    n: { value: 1.5, min: 1, max: 2, step: 0.1, label: 'Thickness exponent of Pmax n' },
    courant: { value: 0.5, min: 0.05, max: 2, step: 0.05, label: 'Sub-step Courant number' },
  },

  // sub-steps so that an elastic wave crosses at most `courant` of any element per sub-step
  substeps({ dt, p, ne, alt, c, h, state }) {
    const k = p.Y / (PHYSICS.rhoIce * (1 - p.nu * p.nu));
    let rate = 0;                                  // largest c_E / altitude, 1/s
    for (let e = 0; e < ne; e++) {
      const A = c[e];
      if (!(A > 0) || !(alt[e] > 0)) continue;
      const cE2 = k * (1 - state.d[e]) * Math.exp(-p.C * (1 - A)) * (h[e] / A) / Math.max(h[e], H_FLOOR);
      rate = Math.max(rate, Math.sqrt(cE2) / alt[e]);
    }
    return Math.max(1, Math.ceil(dt * rate / p.courant));
  },

  createState(ne) {
    return {
      sxx: new Float64Array(ne), syy: new Float64Array(ne), sxy: new Float64Array(ne),   // σ, Pa
      d: new Float64Array(ne),                                                           // damage
    };
  },

  stress(ctx) {
    const { ne, exx, eyy, exy, h, c, dt, p, state } = ctx;
    const { sxx, syy, sxy, d } = state;
    const f = 1 / (1 - p.nu * p.nu);
    for (let e = 0; e < ne; e++) {
      const A = c[e];
      if (!(A > 0)) {                                   // open water: no stress
        sxx[e] = syy[e] = sxy[e] = 0;
        ctx.sxx[e] = ctx.syy[e] = ctx.sxy[e] = 0;
        continue;
      }
      const conc = Math.exp(-p.C * (1 - A));
      const E = p.Y * (1 - d[e]) * conc;
      const lambda = p.lambda0 * Math.pow((1 - d[e]) * conc, p.alpha - 1);
      const Pmax = p.Pstar * Math.pow(h[e] / A, p.n) * conc;   // h / A = slab thickness, h0 = 1 m
      const sN = 0.5 * (sxx[e] + syy[e]);
      const P = sN < -Pmax ? Pmax / sN : (sN < 0 ? -1 : 0);
      const r = lambda / (lambda + dt * (1 + P));
      const k = dt * E * f;
      sxx[e] = r * (k * (exx[e] + p.nu * eyy[e]) + sxx[e]);
      syy[e] = r * (k * (p.nu * exx[e] + eyy[e]) + syy[e]);
      sxy[e] = r * (k * (1 - p.nu) * exy[e] + sxy[e]);
      ctx.sxx[e] = sxx[e]; ctx.syy[e] = syy[e]; ctx.sxy[e] = sxy[e];
    }
  },
};
