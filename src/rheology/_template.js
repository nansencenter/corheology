// Template for a new rheology. Copy this file, rename it, fill it in, and add
// one line to src/rheology/index.js. The control panel builds the parameter
// inputs from `params` automatically.
//
// A rheology only turns strain rate (and its own memory) into stress. It does
// not move nodes, know about the mesh, or handle boundaries: the numerics and
// physics modules do that.
//
// All per-element arrays are typed arrays of length ne (number of triangles).
//
// Nodal scheme: there (model/nodal.js) nodes carry the ice of their Voronoi cells, and the stress
// belongs to the edges between neighbouring cells (numerics/edges.js). Without more, the model calls
// prepare() and stress() for the edges with ice, in short pieces: everything below that is said of a
// triangle then holds for an edge. It has its own memory, and as c, h, area and size the means of its two
// cells. The size of a cell is the mean distance to its neighbours. A rheology with damage should have it
// in the cells: see edgeStress() and cellDamage(). The option damageAt = 'edges' (model/nodal.js) does
// without these two. Both schemes call substeps() with triangles or cells;
// the altitude of a cell is the smallest one of the triangles around. createState() gets the number of all
// nodes, and the state of a cell is the mean of its edges.
//
// Threads: the model may call prepare() and stress() in several threads at
// once, each with its own contiguous range of triangles: ctx.ne is then the
// size of the range, and the arrays in ctx (state included) are views of it.
// So compute each triangle from its own values only, and keep memory only in
// the state or in ctx.work (each thread has its own work), not in variables
// of the module. Only rheologies listed in index.js run on threads (the
// helper threads find them by id); others run on one thread.
// Elements are removed during a run (ice leaving through an open boundary) and
// replaced by remeshing; the model compacts and remaps every array in the
// object returned by createState, so keep all per-element memory there, one
// value per element per array. Remeshing gives new triangles the area-weighted
// average of the old ones they overlap, so store intensive quantities (damage,
// stress), not amounts. State arrays named sxx, syy, sxy are taken to be the
// stress: when the ice moves, the model scales them with the element's area
// ratio (old / new area), as it does c and h (as in the neXtSIM code).

export default {
  id: 'template',                      // unique, used in code and URLs
  name: 'Template rheology',           // shown in the Rheology tab
  description: 'One sentence on what it does.',
  reference: 'Author et al. (year), Journal, doi',

  // Parameters shown in the Rheology tab. `value` is the default.
  params: {
    E: { value: 5.96e8, min: 0, max: 1e10, step: 1e7, unit: 'Pa', label: 'Young modulus' },
  },

  // Optional. Number of sub-steps per model time step. Explicit schemes for
  // stiff rheologies (elastic waves, as in BBM) need sub-steps much shorter
  // than the model step dt; each sub-step recomputes strain rate, stress and
  // node velocities on the same mesh, and stress() gets dt / N as ctx.dt.
  // Called once per step with dt (s), p (parameters), dx (nominal mesh
  // resolution, m), res (√(mean triangle area), m), and per element (length ne): alt (smallest altitude of the
  // triangle, m), size (mean edge length, m), hm (node mass per unit area of the
  // triangle's lightest node, as a slab thickness mass / ρ_i, m), c, h, and state.
  // Leave out for one sub-step.
  substeps({ dt, p, dx, ne, alt, size, hm, c, h, state }) { return 1; },

  // Optional. Set true only if the rheology gives no resistance to
  // compression (like free drift): the model then stops nodes that would pile
  // ice up beyond the "largest slab thickness" setting.
  pileGuard: false,

  // Optional. Set true if there is never any stress (free drift). The nodal scheme then
  // solves the momentum equation only.
  noStress: false,

  // Optional. Called once per model step, before the sub-steps, with the same
  // ctx as stress() (but ctx.dt is the full step). Use it to precompute terms
  // that stay fixed during the sub-steps (they depend on h, c or area, which
  // change only when nodes move). Store them in ctx.work: scratch memory the
  // model keeps between steps but never remeshes; reallocate there when
  // ctx.ne is larger than your arrays (they may be longer than ne).
  prepare(ctx) {},

  // Per-element memory, e.g. stress for elastic rheologies or damage.
  createState(ne, p) {
    return { sxx: new Float64Array(ne), syy: new Float64Array(ne), sxy: new Float64Array(ne) };
  },

  // Called every sub-step. ctx holds, per element (length ne):
  //   exx, eyy, exy   strain rate, 1/s
  //   h               effective thickness = ice volume per unit area, m
  //   c               concentration, 0..1   (slab thickness is h / c)
  //   area            element area, m²
  //   size            element size Δx: mean edge length of the triangle, m
  // and also: ne, dt (s, the sub-step), dx (nominal mesh resolution: the mean edge length set in the Mesh tab, m),
  // res (mesh resolution as neXtSIM measures it, √(mean triangle area) of the initial mesh, m; use it
  // for size effects on strength), p (parameter values by name), state (from createState),
  // work (filled by prepare).
  // Write the vertically averaged stress (Pa) into ctx.sxx, ctx.syy, ctx.sxy.
  // The model turns it into nodal forces as ∇·(σ h/c), h/c = slab thickness.
  // If the state has a damage array `d`, the Display tab can show it.
  stress(ctx) {
    const { ne, exx, eyy, exy, dt, p, state } = ctx;
    for (let e = 0; e < ne; e++) {
      // example: linear elastic memory, σ += E dt ε̇ (not a useful sea-ice rheology)
      state.sxx[e] += p.E * dt * exx[e];
      state.syy[e] += p.E * dt * eyy[e];
      state.sxy[e] += p.E * dt * exy[e];
      ctx.sxx[e] = state.sxx[e]; ctx.syy[e] = state.syy[e]; ctx.sxy[e] = state.sxy[e];
    }
  },

  // Optional, for the nodal scheme only: stress() in two parts, for a rheology with damage. With damage in
  // the cells, the stress is calmer and fractures depend less on the mesh than with damage at each edge.
  // An example is bbm.js.
  //   ice          what edgeStress() must know about the ice, by names, one value per cell; true if
  //                cellDamage() changes it. prepare(), called for the cells, writes the first values
  //                into ctx.ice[name] (there is no ctx.ice in the element scheme)
  //   edgeStress   writes the new stress of the edges into state.sxx, state.syy, state.sxy, from their strain
  //                rate; no other part of the state belongs to the edges. ctx.ice[name] is the mean of the
  //                two cells. There is no c, h, area, size or work here
  //   cellDamage   does the rest, for the cells: all but the stress in the state belongs to them. ctx.sxx,
  //                ctx.syy and ctx.sxy are the mean stress of their edges. Writes into ctx.keep the part of the
  //                stress that is left (1: all of it); an edge keeps the mean part of its two cells. A
  //                pressure that the ice keeps or gains on top of that goes into ctx.held, as a mean stress in Pa
  //                (negative: pressure; 0 at the start of each step, and where ctx.keep is 1)
  // ice: { stiffness: true },
  // edgeStress(ctx) {},
  // cellDamage(ctx) {},
};
