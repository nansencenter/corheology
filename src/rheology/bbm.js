// BBM: Brittle Bingham–Maxwell rheology, as in neXtSIM v2.
//
// Equations follow Ólason et al. (2026), GMD 19, 6467–6496, Sect. 3.3
// (numbers below are that paper's). Parameter values are those of neXtSIM's
// operational 10 km configuration where it sets them (C = 30, P* = 7 kPa,
// c_ref = 1.35 MPa; c_ref as in Ólason et al. 2026, Table 1), and neXtSIM's
// defaults otherwise, which are those of Ólason et al. (2022), JAMES 14,
// e2021MS002685.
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
// Damage, after σ' each sub-step. Mohr–Coulomb envelope τ = c − μ σN (32),
// capped at high compression by N:
//   c = c_ref √(l_ref / R),  N = N_ref √(l_ref / R)         (2022, Eqs. 22, 30)
// with R the mesh resolution as neXtSIM measures it: √(mean triangle area) of
// the initial mesh (ctx.res; ≈ 0.65 × the mean edge length).
//   d_crit = −N / σN          if σN < −N                         (45)
//          = c / (τ + μ σN)   if τ > c − μ σN
// (if both apply, the smaller d_crit, so the stress ends inside both limits).
// If 0 < d_crit < 1 the stress is outside the envelope and
//   d ← d + (1 − d_crit)(1 − d) f,   σ ← σ' − (1 − d_crit) σ' f          (43, 44)
// with f = 1 (Ólason et al. 2026: the stress returns to the envelope in one
// sub-step) or, with the option `slowDamage`, f = Δt / t_d (Ólason et al.
// 2022, Eqs. 36, 38), t_d = Δx / c_E, c_E = √(E / (2 (1 + ν) ρ)) the shear-wave
// speed (2022, Eq. 29).
//
// Healing (2022, Eq. 32): ḋ = −1 / t_h with t_h = k_th / ΔT. The model has no
// thermodynamics yet, so t_h is a parameter (15 days = 15 days/20 K × 20 K).
// Applied every sub-step as d ← max(0, d − Δt / t_h), which adds up to the
// same as once per model time step.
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
  description: 'Elasto-visco-brittle rheology of neXtSIM v2: elastic and viscous stress, '
    + 'resistance to ridging, damage on a Mohr–Coulomb envelope, and healing.',
  reference: 'Ólason et al. (2022), JAMES, doi:10.1029/2021MS002685; Ólason et al. (2026), GMD, doi:10.5194/gmd-19-6467-2026',

  params: {
    Y: { value: 5.9605e8, min: 1e6, max: 1e10, step: 1e7, unit: 'Pa', label: 'Young modulus Y' },
    nu: { value: 1 / 3, min: 0, max: 0.49, step: 0.01, label: 'Poisson ratio ν' },
    lambda0: { value: 1e7, min: 1e3, max: 1e9, step: 1e6, unit: 's', label: 'Undamaged relaxation time λ0' },
    alpha: { value: 5, min: 1, max: 10, step: 0.5, label: 'Damage exponent of viscosity α' },
    C: { value: 30, min: 0, max: 50, step: 1, label: 'Concentration exponent C' },
    Pstar: { value: 7e3, min: 0, max: 1e6, step: 1e3, unit: 'Pa', label: 'Ridging strength P*' },
    n: { value: 1.5, min: 1, max: 2, step: 0.1, label: 'Thickness exponent of Pmax n' },
    cref: { value: 1.35e6, min: 0, max: 1e8, step: 1e5, unit: 'Pa', label: 'Cohesion at the reference scale c_ref' },
    lref: { value: 0.1, min: 0.01, max: 10, step: 0.01, unit: 'm', label: 'Reference length scale l_ref' },
    mu: { value: 0.7, min: 0, max: 2, step: 0.05, label: 'Internal friction coefficient μ' },
    Nref: { value: 1e10, min: 1e6, max: 1e12, step: 1e9, unit: 'Pa', label: 'Compressive stress limit at the reference scale N_ref' },
    heal: { value: 15, min: 0.1, max: 1000, step: 1, unit: 'days', label: 'Healing time t_h' },
    slowDamage: { value: 0, min: 0, max: 1, step: 1, label: 'Damage over t_d (1: Ólason 2022; 0: 2026, at once)' },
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

  // Once per model step: the terms that do not change between sub-steps.
  // ctx.work is scratch memory kept by the model between steps (never
  // remeshed); arrays there may be longer than ne.
  prepare({ ne, h, c, p, work }) {
    if (!work.conc || work.conc.length < ne) {
      work.conc = new Float64Array(ne); work.Pmax = new Float64Array(ne);
    }
    const { conc, Pmax } = work;
    for (let e = 0; e < ne; e++) {
      const A = c[e];
      if (A > 0) {
        conc[e] = Math.exp(-p.C * (1 - A));                       // e^(−C(1−A))
        Pmax[e] = p.Pstar * Math.pow(h[e] / A, p.n) * conc[e];    // h / A = slab thickness, h0 = 1 m
      } else conc[e] = Pmax[e] = 0;                               // open water
    }
  },

  stress(ctx) {
    const { ne, exx, eyy, exy, dt, dx, res, p, state, work } = ctx;
    const { sxx, syy, sxy, d } = state;
    const { conc, Pmax } = work;
    const out1 = ctx.sxx, out2 = ctx.syy, out3 = ctx.sxy;
    const nu = p.nu, mu = p.mu, Y = p.Y, lambda0 = p.lambda0, am1 = p.alpha - 1;
    const pow4 = am1 === 4;                                 // α = 5: (·)^4 without Math.pow
    const f = 1 / (1 - nu * nu);
    const scale = Math.sqrt(p.lref / res);                 // size effect, R = √(mean triangle area)
    const coh = p.cref * scale, Nmax = p.Nref * scale;     // cohesion, compressive limit, Pa
    const healStep = dt / (p.heal * 86400);
    const slow = !!p.slowDamage, shear = 1 / (2 * (1 + nu) * PHYSICS.rhoIce);
    for (let e = 0; e < ne; e++) {
      const cf = conc[e];
      if (cf === 0) {                                      // open water: no stress
        sxx[e] = syy[e] = sxy[e] = 0;
        out1[e] = out2[e] = out3[e] = 0;
        continue;
      }
      let de = d[e];
      if (de > 0) { de -= healStep; if (de < 0) de = 0; }   // healing
      const q = (1 - de) * cf;                             // (1 − d) e^(−C(1−A))
      const E = Y * q;
      const lambda = lambda0 * (pow4 ? (q * q) * (q * q) : Math.pow(q, am1));
      let s1 = sxx[e], s2 = syy[e], s3 = sxy[e];
      const sN = 0.5 * (s1 + s2), pm = Pmax[e];
      const P = sN < -pm ? pm / sN : (sN < 0 ? -1 : 0);
      const r = lambda / (lambda + dt * (1 + P));
      const k = dt * E * f;
      const e1 = exx[e], e2 = eyy[e];
      s1 = r * (k * (e1 + nu * e2) + s1);
      s2 = r * (k * (nu * e1 + e2) + s2);
      s3 = r * (k * (1 - nu) * exy[e] + s3);

      // damage: bring σ' back onto the envelope
      const sN1 = 0.5 * (s1 + s2), half = 0.5 * (s1 - s2);
      const tau = Math.sqrt(half * half + s3 * s3);
      let dcrit = 1;
      if (sN1 < -Nmax) dcrit = -Nmax / sN1;
      if (tau > coh - mu * sN1) dcrit = Math.min(dcrit, coh / (tau + mu * sN1));
      if (dcrit > 0 && dcrit < 1) {
        const w = slow ? Math.min(1, dt * Math.sqrt(E * shear) / dx) : 1;   // Δt / t_d
        de += (1 - dcrit) * (1 - de) * w;
        const keep = 1 - (1 - dcrit) * w;
        s1 *= keep; s2 *= keep; s3 *= keep;
      }
      d[e] = de; sxx[e] = s1; syy[e] = s2; sxy[e] = s3;
      out1[e] = s1; out2[e] = s2; out3[e] = s3;
    }
  },
};
