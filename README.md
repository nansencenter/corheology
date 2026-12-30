# Corheology

Welcome! **Corheology** is a Lagrangian sea-ice dynamics model that runs entirely
in your web browser. There is nothing to install or compile: open the page and the
simulation runs on your own computer, drawing the results as it computes them.

**Run it here: https://nansencenter.github.io/corheology/**

The project is meant to be developed together. Colleagues anywhere can read the
code, try a new sea-ice rheology, and propose it through a pull request.

Open the page with `#run` at the end of the address to start the model
straight away. **Copy link** (top left of the map) copies a link with the
current settings, those that differ from the defaults, for example
`…/corheology/#heal=15&wind-speed=8&field=shear`; add `&run` to start the
model when the link is opened. The settings travel after `#`, so this works
on a static host.

## The model

- **Lagrangian ice.** The ice is a cloud of points that move with the ice and are
  connected into a triangular mesh, as in [neXtSIM](https://github.com/nansencenter/nextsim).
- **Momentum equation (simplified).** In the slab form of the neXtSIM code,
  per unit area: `m du/dt = τ_air + τ_water − m f k × u + ∇·(σ h)`, where m
  is the slab mass ρ h/c (h the effective thickness, c the concentration) and
  the drag is not multiplied by c. The terms are wind stress, water drag
  (ocean currents are zero for now), the Coriolis force and internal stress.
  Nodes with no ice around are not solved; their velocities are smoothed out
  from the ice. Stress scales with each triangle's change of
  area, like c and h. Water drag is turned by the ocean
  turning angle (20°). Drag coefficients (air 2.125 × 10⁻³, water
  6.1625 × 10⁻³) and air density (1.22 kg/m³); all can be changed in the Forcing
  tab. Sea-surface tilt and landfast-ice grounding are not included.
- **Rheology.** The internal stress σ comes from a pluggable rheology module:
  1. Free drift (no internal stress)
  2. BBM, Brittle Bingham–Maxwell, as in neXtSIM v2: elastic and viscous
     stress, resistance to ridging, damage when the stress reaches the
     Mohr–Coulomb envelope, and healing. Equations from Ólason et al. (2026,
     GMD, Sect. 3.3). Parameters from neXtSIM's operational 10 km
     configuration (concentration exponent C = 30, ridging strength
     P* = 7 kPa, cohesion c_ref = 1.35 MPa), otherwise defaults from 
     (Ólason et al., 2022, JAMES), with internal friction μ = 0.7. Cohesion scales
     as √(l_ref / R) with R = √(mean triangle area)
     (6.75 km on the 10 km mesh). Damage grows over
     the time t_d an elastic shear wave takes to cross the triangle, so the
     stress returns to the envelope over several sub-steps (option: at once,
     as Ólason et al., 2026); the ridging threshold uses the
     effective thickness; ice in lower concentration heals more slowly; and
     there is no stress where the concentration is 10% or less. Ice that breaks
     loses pressure along with shear stress, as in neXtSIM: the stress moves
     towards zero. The parameter γ changes this direction, as in Plante and
     Tremblay (2021), The Cryosphere, 15, 5623–5638,
     doi:10.5194/tc-15-5623-2021. At −90° (default) the stress always moves towards
     zero; at 0°, ice under pressure loses only shear stress; above 0° its
     pressure rises, and broken ice widens. The larger γ, the smaller the
     angle at which fractures cross: in squeezed floes 74° at −90°, 68° at 0° and
     53° at 54°; on the Arctic 78° at −90° and about 60° from 0° on. The ice also
     becomes stronger: at 0° it drifts about 10% slower and ridges less. Without
     thermodynamics, the healing time is a constant (5 days by default). Stiff
     rheologies are stepped with sub-steps: for BBM 200 per time step by
     default, or (setting 0) automatically, short
     enough for elastic waves to cross the smallest triangle. Nodes move
     with the mean velocity over the
     sub-steps, and the deformation shown comes from that
     motion; the velocity after the last sub-step rings with elastic waves.
- **Idealised setup.** The Mesh tab offers an idealised funnel instead of
  the Arctic: by default 400 km wide at the top, 500 km high, narrowing into
  a nose 100 km long and 100 km wide, with 100%, 1 m ice down to the nose.
  The walls are closed, the top and the end of the nose open. It is placed
  at the North Pole of the map projection, so the Coriolis parameter is
  close to its polar value. The dimensions and the ice can be changed; the
  mesh resolution switches to 5 km.
- **Domain.** Built from a satellite sea-ice concentration (SIC) map: water
  within 100 km of ice (SIC > 0) and north of 65°N, keeping the largest
  connected region. Where the domain meets land the boundary is **closed**:
  ice cannot pass and piles up against it. Where it meets water the boundary is
  **open**: ice leaves the domain and disappears. The threshold, margin and
  latitude can be changed in the Mesh tab.
- **Mesh.** The domain outline is resampled to the mesh resolution (20 km by
  default), the interior is filled with randomly placed (Poisson-disk) nodes so
  the mesh has no preferred directions, and the nodes are joined by Delaunay
  triangulation. Each boundary edge is closed (land) or open (water).
- **Initial ice.** Concentration from OSI SAF (AMSR, 1 November 2026) and
  thickness from AWI CS2SMOS (1–7 November 2026), averaged onto each triangle.
  Satellite SIC underestimates thin and broken ice, and ice strength falls
  steeply with concentration, so SIC s below 40 % is raised along a logarithm,
  1 + 99 ln(1 + s) / ln(41) % (10 % → 65 %), and SIC from 40 % up counts as
  100 % (adjustable in the Mesh tab). Volume is concentration × CS2SMOS
  thickness, so it grows with the concentration.
  The domain itself still comes from the 15 March 1998 SIC map.
- **Forcing.** A spatially uniform, constant wind. You set its speed and direction
  in the control panel.
- **Boundaries in motion.** Nodes on closed (land) boundaries stay fixed, so ice
  pushed against land piles up: each triangle keeps its ice area and volume, so
  concentration rises to 1 and the ice then gets thicker. Triangles that drift
  out through an open boundary are removed with their ice (checked every 4
  steps).
- **Remeshing.** As the mesh moves with the ice, it is repaired locally:
  edges shorter than half the resolution are collapsed, edges longer than 1.8 ×
  the resolution are split, edges of thin triangles are flipped, and flat
  slivers on the mesh outline are trimmed. Ice is moved to the new triangles by
  exact polygon overlap, so ice area and volume are conserved to rounding error.
  Land nodes never move.
- **Nodal scheme (experimental).** The Numerics tab offers a second scheme,
  which stores everything on the nodes. Each node carries the ice area and
  volume of its Voronoi cell, the area closer to it than to any other node;
  the map then shows these cells. The triangulation only tells
  which nodes are neighbours; its edges change where nodes slide past each
  other. Instead of remeshing, nodes are added where they get sparse and
  removed where they crowd, which conserves ice area and volume. A node with
  less than 5% ice becomes open water, and its neighbours get the ice. The
  outline of the domain stays fixed: nodes stop at the coast, and ice leaves
  through the open boundary. Nodes on the outline hold no ice, so a strip of
  open water, half a cell wide, stays along it (about 4% of the domain at 20
  km). Where nodes slide past each other, their cells change shape although
  the ice neither opens nor closes; neighbouring cells then exchange ice, so
  that compact ice stays compact. This smooths concentration and thickness a
  little: over 0.8 cell widths after 500% shear, against 0.6 in the element
  scheme. The strain rate belongs to the edges between neighbouring nodes: an
  edge takes the mean over the two triangles beside it, as proposed by Liu et
  al. (2009), J. Sound Vib., 320, 1100–1130, doi:10.1016/j.jsv.2008.08.027.
  Triangles that touch open water are left out, because no velocity is solved
  there. The stress belongs to the edges too, and the damage to the cells: an
  edge has the mean stiffness of its two cells, and a cell is damaged by the
  mean stress of its edges. In the cells, the stress would miss part of the
  motion: where nodes zigzag, the triangles deform, but the mean over a cell
  hardly shows it, and BBM would not resist. In a closed box, 3% of the ice
  area would then ridge in a day of wind of 10 m/s. With the stress on the
  edges this ice holds, as in the element scheme. The forces of the stress on
  the nodes are the exact counterpart of the strain rate, so that the scheme
  neither makes nor loses energy. Ice can lean on the coast across the strip
  of open water. An edge keeps its stress as long as its two nodes are
  neighbours; a new one starts with the mean stress of its cells. Damage moves
  with its node; the exchange of ice between cells leaves it out, because it
  would blur narrow fractures. After a day of the same wind on the Arctic at 20
  km, mean drift and damage are within 2% of the element scheme's, and 10% less
  ice has ridged. Fractures depend less on the mesh: when a floe is squeezed
  until it breaks, turning a regular mesh does not turn the fractures, while in
  the element scheme they turn by about 0.7° per degree; and the same ice
  breaks in nearly the same places on different nodes. But the fractures are
  wider, partly because a cell covers twice the area of a triangle: on the
  Arctic at 10 km, the bands of damage are about 30 km wide, against 20 km in
  the element scheme. Two settings in the Numerics tab change this; both are off
  by default. With the damage at the edges too, each edge breaks on its own, and
  the map shows the edges: the bands of damage are about a quarter narrower, and
  a step takes 15% less time. But where fractures form depends more on the mesh,
  though still less than in the element scheme. And broken ice can even out its
  stress. Neighbouring edges with different damage differ in stiffness, but they
  deform together. So the stiffer one takes more of the stress, which makes maps
  of the stress noisy. With this setting, the stress of broken ice moves towards
  the mean of the edges around it within a given time. With half an hour, the
  noise at 10 km falls to a half, and with damage at the edges to a third. The
  damage is not smoothed, and the zones that slide stay as narrow; the ice
  drifts about 1% slower.
- **Threads.** The sub-steps (strain rate, stress, forces, velocities) can
  be shared between threads, each taking a compact patch of the mesh; set the
  number in the Numerics tab (default 2). At 10 km, BBM runs 1.9× faster on
  2 threads and 3× on 4 than on one. The nodal scheme takes about 10% longer
  than the element scheme. Threads need shared memory, which browsers allow
  only on cross-origin isolated pages; `coi-sw.js`, a small service worker,
  makes the page isolated on static hosting (the page reloads once on the first
  visit). Otherwise the model runs on one thread. In the element scheme,
  results differ from one thread only by rounding, and are reproducible for a
  given number of threads. In the nodal scheme they are the same to the last
  bit for any number of threads.
- **Not yet included.** Thermodynamics, ocean currents and realistic atmospheric
  forcing will come later.

## Code layout

The code is split into blocks that can be changed independently:

```
index.html      page: Arctic map on the left, control panel on the right
coi-sw.js       service worker for cross-origin isolation (threads)
style.css
src/
  app/        user interface (main.js); the model runs in a Web Worker (worker.js)
  model/      initial ice on the mesh; one time step of the Lagrangian model
              (model.js), the sub-step loop (substep.js), threads (pool.js,
              helper.js); the nodal scheme (nodal.js, nodalsteps.js)
  geo/        projection, coastline, land mask
  mesh/       initial mesh (generate.js), local remeshing (remesh.js),
              spatial numbering for speed (order.js); for the nodal scheme:
              fixed outline (outline.js), Voronoi cells (voronoi.js), local
              changes of their triangulation (flips.js), exchange of ice between
              the cells (exchange.js), adding and removing nodes (renode.js)
  numerics/   discretisation on triangles (fem.js), time stepping; for the
              nodal scheme: strain rate, stress and forces on the edges
              between neighbouring nodes (edges.js)
  physics/    momentum equation, wind, water drag, Coriolis
  rheology/   one file per rheology, plus a registry (index.js)
              and a commented template (_template.js)
  render/     drawing on the map
  vendor/     third-party code: Delaunator (ISC), robust-predicates (Unlicense)
data/         sea-ice concentration grid (JSON, converted from NetCDF)
tools/        data preparation scripts
tests/        checks that run in Node: node --test tests/
```

## Run it locally

The code uses JavaScript modules, which browsers will not load from a file you
double-click. Serve the folder instead:

```sh
python3 -m http.server 8000
# then open http://localhost:8000
```

## Data

All grids are 25 km EASE2 north (Lambert azimuthal equal-area), cropped to
6000 × 6000 km around the pole.

- `data/sic_19980315.json`: sea-ice concentration, 15 March 1998, EUMETSAT
  OSI SAF climate data record v3 (OSI-450-a, doi:10.15770/EUM_SAF_OSI_0013).
  Defines the model domain. Copyright EUMETSAT. Licence (from the product's
  metadata): free of charge for every user; "Copyright EUMETSAT" must be shown
  with any product displayed (the page does so); no warranty.
- `data/sic_20261101.json`: sea-ice concentration, 1 November 2026, EUMETSAT
  OSI SAF interim climate data record v3, AMSR series (OSI-438-a). Initial
  concentration. Copyright EUMETSAT. Licence: CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/).
- `data/sit_20261101.json`: sea-ice thickness, 1–7 November 2026, AWI CS2SMOS
  v3.00 (CryoSat-2, Sentinel-3A/B and SMOS), averaged from 12.5 km. Initial
  thickness. The satellite pole hole is filled by linear interpolation from the
  surrounding cells. Ricker et al. (2017), The Cryosphere, 11, 1607–1623,
  doi:10.5194/tc-11-1607-2017. Credit: Alfred-Wegener-Institut (AWI). The
  product's metadata state no licence; for its terms of use, contact
  cs2smos-support@awi.de (the publisher contact in the metadata).

To use another date, download the file from https://osi-saf.eumetsat.int/products/osi-450-a
and convert it (needs `ncdump` from the NetCDF tools):

```sh
node tools/sic_to_json.mjs ice_conc_nh_ease2-250_cdr-v3p0_YYYYMMDD1200.nc data/sic_YYYYMMDD.json
node tools/sit_to_json.mjs W_XX-ESA,SMOS_CS2_..._l4sit.nc data/sit_YYYYMMDD.json
```

Then set the file names in `FILES` at the top of `src/app/main.js`.

## Contributing

Add a new rheology as one file in `src/rheology/`, starting from
`src/rheology/_template.js`, add one line to `src/rheology/index.js`, and open
a pull request. A rheology turns strain rate (and its own memory, such as
damage) into stress; it does not need to know about the mesh or the
boundaries. It serves both schemes: with ice on the nodes, the edges between
them take the place of the triangles. A rheology with damage should then keep it
in the cells (see `edgeStress` and `cellDamage` in the template). A stiff
rheology can ask for sub-steps (see `substeps`). The model may run a rheology on
several threads at once, each on its own range of triangles, so treat each
triangle on its own and keep all memory in the state or `ctx.work`. Rheologies
listed in `index.js` can use threads; others run on one thread. Run
`node --test tests/` before submitting.
The same checks run automatically on every pull request (GitHub Actions), and
the pull request form asks for a short description, the paper the equations
come from, and a screenshot with a Copy link of the settings.

## How to cite

Anton Korosov. (2026). nansencenter/corheology: Corheology v1.0 (Version v1.0)
[Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25374711

The same is in `CITATION.cff` ("Cite this repository" on GitHub).

## License

MIT. See [LICENSE](LICENSE).
