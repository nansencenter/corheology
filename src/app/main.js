// Entry point of the user interface.
// Stage 2: load the SIC grid, build the model domain and its boundaries,
// generate the triangular mesh, draw the map.
// The model itself (mesh, physics, rheology) is added in later stages.

import { loadGrid, toLatLon, LAND } from '../geo/grid.js';
import { buildDomain, contour } from '../geo/domain.js';
import { generateMesh } from '../mesh/generate.js';
import { createMap } from '../render/map.js';

const SIC_FILE = 'data/sic_19980315.json';
const $ = id => document.getElementById(id);

// --- tabs -------------------------------------------------------------------
const tabs = document.querySelectorAll('#tabs [role="tab"]');
for (const tab of tabs) {
  tab.addEventListener('click', () => {
    for (const t of tabs) {
      const on = t === tab;
      t.setAttribute('aria-selected', on);
      $('tab-' + t.dataset.tab).hidden = !on;
    }
  });
}

// --- run controls (no model yet) --------------------------------------------
function setRunning(running) {
  $('run').disabled = running;
  $('stop').disabled = !running;
}
$('run').addEventListener('click', () => setRunning(true));
$('stop').addEventListener('click', () => setRunning(false));
$('restart').addEventListener('click', () => {
  setRunning(false);
  $('clock').textContent = 't = 0 h';
});

// --- map and domain ---------------------------------------------------------
const map = createMap($('map'));
let grid, domain, coast, mesh;

function domainOptions() {
  return {
    minSIC: Number($('min-sic').value),
    marginKm: Number($('margin').value),
    minLat: Number($('min-lat').value),
  };
}

const fmt = (v, unit = '', d = 0) =>
  `${v.toLocaleString('en', { minimumFractionDigits: d, maximumFractionDigits: d })} ${unit}`.trim();
const list = rows => rows.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('');

function rebuildDomain() {
  domain = buildDomain(grid, domainOptions());
  const s = domain.stats;
  $('domain-stats').innerHTML = list([
    ['Domain area', fmt(s.areaKm2 / 1e3, 'thousand km²')],
    ['Ice area (SIC > threshold)', fmt(s.iceAreaKm2 / 1e3, 'thousand km²')],
    ['Closed boundary', fmt(s.closedKm, 'km')],
    ['Open boundary', fmt(s.openKm, 'km')],
    ['Boundary rings (outer + islands)', s.rings],
  ]);
  rebuildMesh();
}

function rebuildMesh() {
  mesh = generateMesh(domain, { h: Number($('resolution').value) * 1000, seed: Number($('seed').value) });
  map.setData(grid, domain, coast, mesh);
  const s = mesh.stats;
  $('mesh-stats').innerHTML = list([
    ['Nodes', fmt(s.nodes)],
    ['Triangles', fmt(s.triangles)],
    ['Edge length min / mean / max', `${fmt(s.edgeMinKm)} / ${fmt(s.edgeMeanKm)} / ${fmt(s.edgeMaxKm, 'km')}`],
    ['Smallest angle', `${fmt(s.minAngle, '', 1)}°`],
    ['Angles below 30°', fmt(s.below30Pct, '%', 2)],
    ['Mesh area', fmt(s.areaKm2 / 1e3, 'thousand km²')],
    ['Closed / open boundary', `${fmt(s.closedKm)} / ${fmt(s.openKm, 'km')}`],
    ['Small islands left out', s.islandsDropped],
  ]);
}

for (const id of ['min-sic', 'margin', 'min-lat'])
  $(id).addEventListener('change', rebuildDomain);
for (const id of ['resolution', 'seed'])
  $(id).addEventListener('change', rebuildMesh);

for (const [id, layer] of [['show-sic', 'sic'], ['show-domain', 'domain'],
  ['show-mesh', 'mesh'], ['show-boundary', 'boundary'], ['show-graticule', 'graticule']]) {
  $(id).addEventListener('change', e => { map.layers[layer] = e.target.checked; map.draw(); });
}

// value under the cursor
$('map').addEventListener('mousemove', e => {
  if (!grid) return;
  const r = e.currentTarget.getBoundingClientRect();
  const [x, y] = map.toModel(e.clientX - r.left, e.clientY - r.top);
  const [fi, fj] = grid.ij(x, y);
  const i = Math.round(fi), j = Math.round(fj);
  if (i < 0 || j < 0 || i >= grid.nx || j >= grid.ny) { $('probe').textContent = ''; return; }
  const k = j * grid.nx + i;
  const [lat, lon] = toLatLon(x, y);
  const v = grid.sic[k];
  const what = v === LAND ? 'land' : `SIC ${v}%${domain.mask[k] ? ', in domain' : ''}`;
  $('probe').textContent =
    `${lat.toFixed(1)}°N ${Math.abs(lon).toFixed(1)}°${lon >= 0 ? 'E' : 'W'} · ${what}`;
});
$('map').addEventListener('mouseleave', () => { $('probe').textContent = ''; });

try {
  grid = await loadGrid(SIC_FILE);
  coast = contour(Uint8Array.from(grid.sic, v => v === LAND), grid.nx, grid.ny, grid);
  $('map-note').textContent = '';
  $('credit').textContent = `Sea-ice concentration ${grid.date}, OSI SAF CDR v3 · ${grid.copyright}`;
  rebuildDomain();
} catch (err) {
  $('map-note').textContent = `Could not load ${SIC_FILE}: ${err.message}`;
  console.error(err);
}
