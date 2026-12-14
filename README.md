# corheology

Welcome! **corheology** is a Lagrangian sea-ice dynamics model that runs entirely
in your web browser. There is nothing to install or compile: open the page and the
simulation runs on your own computer, drawing the results as it computes them.

**Run it here: https://nansencenter.github.io/corheology/**

The project is meant to be developed together. Colleagues anywhere can read the
code, try a new sea-ice rheology, and propose it through a pull request.

## The model

- **Lagrangian ice.** The ice is a cloud of points that move with the ice and are
  connected into a triangular mesh, as in [neXtSIM](https://github.com/nextsimhub).
- **Momentum equation (simplified).**
  `m du/dt = τ_air + τ_water − m f k × u + ∇·σ`
  The terms are wind stress, water drag (ocean currents are zero for now), the
  Coriolis force and internal stress. Sea-surface tilt and landfast-ice grounding
  are not included.
- **Rheology.** The internal stress σ comes from a pluggable rheology module.
  Planned rheologies:
  1. Free drift (no internal stress)
  2. BBM, Brittle Bingham–Maxwell, as in neXtSIM v2
- **Domain.** Built from a satellite sea-ice concentration (SIC) map: water
  within 100 km of ice (SIC > 0) and north of 65°N, keeping the largest
  connected region. Where the domain meets land the boundary is **closed**:
  ice cannot pass and piles up against it. Where it meets water the boundary is
  **open**: ice leaves the domain and disappears. The threshold, margin and
  latitude can be changed in the Mesh tab.
- **Mesh.** The domain outline is resampled to the mesh resolution (50 km by
  default), the interior is filled with randomly placed (Poisson-disk) nodes so
  the mesh has no preferred directions, and the nodes are joined by Delaunay
  triangulation. Each boundary edge is closed (land) or open (water).
- **Forcing.** A spatially uniform, constant wind. You set its speed and direction
  in the control panel.
- **Remeshing.** Triangles with edges that are too short or shapes that are too
  degenerate are removed or rebuilt, and ice volume is conserved when fields are
  moved to the new mesh.
- **Not yet included.** Thermodynamics, ocean currents and realistic atmospheric
  forcing will come later.

## Code layout

The code is split into blocks that can be changed independently:

```
index.html      page: Arctic map on the left, control panel on the right
style.css
src/
  app/        user interface: tabs, Run / Stop / Restart buttons
  geo/        projection, coastline, land mask
  mesh/       points, triangulation, mesh quality, remeshing
  numerics/   discretisation on triangles, time stepping
  physics/    momentum equation, wind, water drag, Coriolis
  rheology/   one file per rheology, plus a registry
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

## Status

Done:
- Stage 0: repository skeleton and page layout.
- Stage 1: Arctic map from the SIC grid, coastline, model domain with closed
  (land) and open (water) boundaries.
- Stage 2: triangular mesh of the domain (about 6,200 nodes at 50 km).

Next: the momentum equation with free drift, then remeshing, BBM and
contributor tools.

## Data

Sea-ice concentration for 15 March 1998 from the EUMETSAT OSI SAF climate data
record v3 (OSI-450-a, doi:10.15770/EUM_SAF_OSI_0013), 25 km EASE2 grid.
Copyright EUMETSAT.

To use another date, download the file from https://osi-saf.eumetsat.int/products/osi-450-a
and convert it (needs `ncdump` from the NetCDF tools):

```sh
node tools/sic_to_json.mjs ice_conc_nh_ease2-250_cdr-v3p0_YYYYMMDD1200.nc data/sic_YYYYMMDD.json
```

Then set `SIC_FILE` in `src/app/main.js`.

## Contributing

Add a new rheology as one file in `src/rheology/` and open a pull request.
The rheology interface and a template file will be added in a later stage.

## License

MIT. See [LICENSE](LICENSE).
