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
data/         coastline
tests/        checks that run in Node
```

## Run it locally

The code uses JavaScript modules, which browsers will not load from a file you
double-click. Serve the folder instead:

```sh
python3 -m http.server 8000
# then open http://localhost:8000
```

## Status

Stage 0 is complete: the repository skeleton and the page layout. The model
itself is not implemented yet. Upcoming stages: map and coastline, mesh,
momentum equation with free drift, remeshing, BBM, contributor tools.

## Contributing

Add a new rheology as one file in `src/rheology/` and open a pull request.
The rheology interface and a template file will be added in a later stage.

## License

MIT. See [LICENSE](LICENSE).
