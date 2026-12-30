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
//   h/c        slab thickness, m
//   σ          vertically averaged stress, Pa (negative = compression)
//   ε̇          strain rate, 1/s;  ε̇12 = ½(∂u/∂y + ∂v/∂x)
//   d          damage, 0 ≤ d < 1
//
// Where c ≤ 0.1 there is no stress and no damage (as in the neXtSIM code).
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
//   Pmax = P* (h / h0)^n e^(−C(1−A)),  h0 = 1 m                         (40)
//        with h the effective thickness, as in the neXtSIM code (the paper
//        writes the slab thickness)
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
//          = c / (τ + μ σN)   otherwise
// If 0 < d_crit < 1 the stress is outside the envelope, and, as in the neXtSIM
// code (Ólason et al., 2022, Eqs. 36, 38; 2026, Eq. 114),
//   d ← d + (1 − d_crit)(1 − d) Δt/t_d,   σ ← σ' − (1 − d_crit) σ' Δt/t_d
//   t_d = Δx / c_s,  c_s = √(E / (2 (1 + ν) ρ))   (shear-wave speed, 2022 Eq. 29)
// with Δx the triangle's mean edge length (ctx.size; in the nodal scheme, the mean
// distance to the neighbours) and E its current, damaged elasticity. Damage thus
// grows over t_d: each sub-step takes the stress a fraction Δt/t_d (typically
// 0.05–0.15) of the way back to the envelope, so it lies outside the envelope for
// a while. With the option slowDamage = 0, Δt/t_d is replaced by 1 and the stress
// returns in one sub-step (Ólason et al., 2026, Eqs. 43, 44: the scheme that paper
// describes for neXtSIM2; the neXtSIM code of 2026-08 uses t_d).
//
// Ice that breaks thus loses pressure along with shear stress: the stress moves towards zero. The parameter gamma
// changes this direction, as γ in Plante and Tremblay (2021), The Cryosphere 15, 5623–5638, Eqs. 20, 21 and 29: where
// σN < τ tan γ, the pressure rises by tan γ for each Pa of shear stress lost (it falls if γ < 0),
//   d_crit = (c + μ (τ tan γ − σN)) / (τ (1 + μ tan γ)),   σ ← σ' − (1 − d_crit) (σ' − (σN − τ tan γ) I) Δt/t_d
// and the damage grows as above. Elsewhere, and beyond −N, the stress moves towards zero; at σN = τ tan γ the two
// directions are the same.
//   γ = −90°  always towards zero, as in neXtSIM (default). The same for all γ ≤ −arctan(1/μ), −55° for μ = 0.7
//   γ = 0     ice under pressure keeps it, and loses only shear stress
//   γ > 0     the pressure rises: ice that breaks pushes its surroundings apart, it widens
// The larger γ, the smaller the angle at which faults cross. For even ice squeezed between two walls and γ ≥ −45°, its
// cosine is ½ (μ + tan γ (1 − ν)/(1 + ν)): with the default μ and ν, 84° at −45° and below, 70° at 0, 58° at 35°.
//
// Healing (2022, Eq. 32), as in the neXtSIM code: ḋ = −e^(−C(1−A)) / t_h, so
// ice in lower concentration heals more slowly; t_h = k_th / ΔT. The model has
// no thermodynamics yet, so t_h is a parameter (neXtSIM's operational value is
// 15 days at ΔT = 20 K). Applied every sub-step, after damage, as
// d ← max(0, d − Δt e^(−C(1−A)) / t_h).
//
// The stress equation is explicit in the strain rate, so it is stepped with
// sub-steps short enough for elastic waves to cross at most `courant` of the
// smallest triangle altitude per sub-step. In an element the wave speed is
// c_E = √(E h / (ρ h_m (1 − ν²))): the internal force acts with the effective
// thickness h, and the node mass per unit area is the slab mass ρ h_m, with
// h_m the lightest of the element's nodes (ctx.hm; see model.js). Squeezed
// triangles, and ice next to much thinner ice, get more sub-steps.
//
// Nodal scheme (model/nodal.js). There the stress belongs to the edges between neighbouring
// cells, and the damage to the cells. The equations are the same, but in two parts: the stress of an
// edge changes with the mean of E and of Pmax of its two cells (edgeStress); the damage of a cell grows
// where the mean stress of its edges is outside the envelope (cellDamage). With the option damageAt = 'edges',
// the damage belongs to the edges too, and each edge is computed like an element (stress).

import { PHYSICS } from '../physics/momentum.js';

const MIN_C = 0.1;            // no stress and no damage at or below this concentration

// The equations for one element, or for one edge or cell of the nodal scheme.

// (42): the part λ / (λ + Δt (1 + P)) of the stress that is left after a sub-step. q = E / Y; sN is σN before it
function left(q, sN, Pmax, dt, lambda0, am1) {
  const lambda = lambda0 * (am1 === 4 ? (q * q) * (q * q) : Math.pow(q, am1));   // α = 5: without Math.pow
  const P = sN < -Pmax ? Pmax / sN : (sN < 0 ? -1 : 0);
  return lambda / (lambda + dt * (1 + P));
}

// (45): d_crit of a stress with the mean σN and the shear stress τ. It is in (0, 1) exactly when the stress is
// outside the envelope, that is, when τ > c − μ σN or σN < −N. turn = max(σN, τ tan γ), or σN beyond −N: if the ice
// broke until no shear stress is left, its mean stress would be σN − turn, 0 where the stress moves towards zero
function critical(sN, tau, turn, coh, mu, Nmax) {
  return sN < -Nmax ? -Nmax / sN : (tau > coh - mu * sN ? (coh + mu * (turn - sN)) / (tau + mu * turn) : 1);
}
const tangent = degrees => Math.tan(degrees * Math.PI / 180);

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
    heal: { value: 5, min: 0.1, max: 1000, step: 1, unit: 'days', label: 'Healing time t_h' },
    slowDamage: { value: 1, min: 0, max: 1, step: 1, label: 'Damage over t_d (1: as the neXtSIM code; 0: at once, Ólason 2026)' },
    gamma: { value: -90, min: -90, max: 75, step: 5, unit: '°', label: 'Direction of stress release γ (−90: towards zero, as the neXtSIM code; 0: only shear stress; above 0: broken ice widens)' },
    nsub: { value: 200, min: 0, max: 5000, step: 10, label: 'Sub-steps per time step (0: automatic, from the Courant number)' },
    courant: { value: 0.5, min: 0.05, max: 2, step: 0.05, label: 'Sub-step Courant number (automatic sub-steps)' },
  },

  // A fixed number of sub-steps (nsub; neXtSIM uses 120), or, with nsub = 0,
  // enough for an elastic wave to cross at most `courant` of any element per
  // sub-step. The automatic count is cautious: water drag and damage damp the
  // elastic waves, and 120 sub-steps of a 15 min step are stable on the
  // 10 km mesh where it asks for about 580.
  substeps({ dt, p, ne, alt, hm, c, h, state }) {
    if (p.nsub > 0) return Math.round(p.nsub);
    const k = p.Y / (PHYSICS.rhoIce * (1 - p.nu * p.nu));
    let rate = 0;                                  // largest c_E / altitude, 1/s
    for (let e = 0; e < ne; e++) {
      const A = c[e];
      if (!(A > MIN_C) || !(alt[e] > 0)) continue;           // no stress there
      const cE2 = k * (1 - state.d[e]) * Math.exp(-p.C * (1 - A)) * h[e] / hm[e];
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
  prepare({ ne, h, c, p, work, state, ice }) {
    if (!work.conc || work.conc.length < ne) {
      work.conc = new Float64Array(ne); work.Pmax = new Float64Array(ne);
    }
    const { conc, Pmax } = work;
    for (let e = 0; e < ne; e++) {
      const A = c[e];
      if (A > MIN_C) {
        conc[e] = Math.exp(-p.C * (1 - A));                       // e^(−C(1−A))
        Pmax[e] = p.Pstar * Math.pow(h[e], p.n) * conc[e];        // effective thickness, h0 = 1 m
      } else conc[e] = Pmax[e] = 0;                               // (nearly) open water: no stress
      if (ice) { ice.q[e] = (1 - state.d[e]) * conc[e]; ice.Pmax[e] = Pmax[e]; }
    }
  },

  stress(ctx) {
    const { ne, exx, eyy, exy, dt, res, size, p, state, work } = ctx;
    const { sxx, syy, sxy, d } = state;
    const { conc, Pmax } = work;
    const out1 = ctx.sxx, out2 = ctx.syy, out3 = ctx.sxy;
    // tan γ here, not after the loop's other constants: there, V8 made this function 30 % slower after a run of the nodal scheme
    const nu = p.nu, mu = p.mu, tanG = tangent(p.gamma), Y = p.Y, lambda0 = p.lambda0, am1 = p.alpha - 1;
    const f = 1 / (1 - nu * nu);
    const scale = Math.sqrt(p.lref / res);                 // size effect, R = √(mean triangle area)
    const coh = p.cref * scale, Nmax = p.Nref * scale;     // cohesion, compressive limit, Pa
    const healStep = dt / (p.heal * 86400);
    const slow = !!p.slowDamage, shear = 1 / (2 * (1 + nu) * PHYSICS.rhoIce);
    for (let e = 0; e < ne; e++) {
      const cf = conc[e];                                  // e^(−C(1−A)), 0 where c ≤ MIN_C
      if (cf === 0) {                                      // (nearly) open water
        sxx[e] = syy[e] = sxy[e] = 0; d[e] = 0;
        out1[e] = out2[e] = out3[e] = 0;
        continue;
      }
      let de = d[e];
      const q = (1 - de) * cf;
      const E = Y * q;
      let s1 = sxx[e], s2 = syy[e], s3 = sxy[e];
      const r = left(q, 0.5 * (s1 + s2), Pmax[e], dt, lambda0, am1);
      const k = dt * E * f;
      const e1 = exx[e], e2 = eyy[e];
      s1 = r * (k * (e1 + nu * e2) + s1);
      s2 = r * (k * (nu * e1 + e2) + s2);
      s3 = r * (k * (1 - nu) * exy[e] + s3);

      // damage: move σ' towards the envelope (onto it with slowDamage = 0)
      const sN = 0.5 * (s1 + s2), half = 0.5 * (s1 - s2), tau = Math.sqrt(half * half + s3 * s3);
      const turn = sN < -Nmax ? sN : Math.max(sN, tanG * tau), dcrit = critical(sN, tau, turn, coh, mu, Nmax);
      if (dcrit > 0 && dcrit < 1) {
        // Δt / t_d (≤ 1 for safety; the sub-steps keep it well below)
        const w = slow ? Math.min(1, dt * Math.sqrt(E * shear) / size[e]) : 1;
        de += (1 - dcrit) * (1 - de) * w;
        const keep = 1 - (1 - dcrit) * w, back = (1 - keep) * (sN - turn);
        s1 = keep * s1 + back; s2 = keep * s2 + back; s3 *= keep;
      }
      // healing, slower in lower concentration
      if (de > 0) { de -= healStep * cf; if (de < 0) de = 0; }
      d[e] = de; sxx[e] = s1; syy[e] = s2; sxy[e] = s3;
      out1[e] = s1; out2[e] = s2; out3[e] = s3;
    }
  },

  // Nodal scheme (see _template.js). What the stress of an edge depends on in its cells: q = E / Y, which
  // changes with the damage, and Pmax
  ice: { q: true, Pmax: false },

  edgeStress({ ne, exx, eyy, exy, dt, p, ice: { q, Pmax }, state: { sxx, syy, sxy } }) {
    const { nu, lambda0 } = p, am1 = p.alpha - 1, f = dt * p.Y / (1 - nu * nu);
    for (let e = 0; e < ne; e++) {
      const s1 = sxx[e], s2 = syy[e], e1 = exx[e], e2 = eyy[e], k = f * q[e];
      const r = q[e] > 0 ? left(q[e], 0.5 * (s1 + s2), Pmax[e], dt, lambda0, am1) : 0;
      sxx[e] = r * (k * (e1 + nu * e2) + s1);
      syy[e] = r * (k * (nu * e1 + e2) + s2);
      sxy[e] = r * (k * (1 - nu) * exy[e] + sxy[e]);
    }
  },

  cellDamage({ ne, dt, res, size, p, sxx, syy, sxy, keep, held, state: { d }, work: { conc }, ice: { q } }) {
    const { mu } = p, tanG = tangent(p.gamma), scale = Math.sqrt(p.lref / res), coh = p.cref * scale, Nmax = p.Nref * scale;
    const healStep = dt / (p.heal * 86400), slow = !!p.slowDamage, shear = p.Y / (2 * (1 + p.nu) * PHYSICS.rhoIce);
    for (let e = 0; e < ne; e++) {
      const s1 = sxx[e], s2 = syy[e], s3 = sxy[e], sN = 0.5 * (s1 + s2), half = 0.5 * (s1 - s2), tau = Math.sqrt(half * half + s3 * s3);
      const turn = sN < -Nmax ? sN : Math.max(sN, tanG * tau), cf = conc[e], dcrit = critical(sN, tau, turn, coh, mu, Nmax);
      let de = d[e];
      keep[e] = 1; held[e] = 0;
      if (cf === 0) de = 0;
      else if (dcrit > 0 && dcrit < 1) {
        const w = slow ? Math.min(1, dt * Math.sqrt(q[e] * shear) / size[e]) : 1;
        de += (1 - dcrit) * (1 - de) * w;
        keep[e] = 1 - (1 - dcrit) * w;
        held[e] = (1 - keep[e]) * (sN - turn);
      }
      if (de > 0) { de -= healStep * cf; if (de < 0) de = 0; }
      d[e] = de; q[e] = (1 - de) * cf;
    }
  },
};
