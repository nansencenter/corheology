// Entry point of the user interface.
// Stage 1: load the SIC grid, build the model domain and its boundaries, draw the map.
// The model itself (mesh, physics, rheology) is added in later stages.

import { loadGrid, toLatLon, LAND } from '../geo/grid.js';
import { buildDomain, contour } from '../geo/domain.js';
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
let grid, domain, coast;

function domainOptions() {
  return {
    minSIC: Number($('min-sic').value),
    marginKm: Number($('margin').value),
    minLat: Number($('min-lat').value),
  };
}

function rebuildDomain() {
  domain = buildDomain(grid, domainOptions());
  map.setData(grid, domain, coast);
  const s = domain.stats;
  const fmt = (v, unit) => `${Math.round(v).toLocaleString('en')} ${unit}`;
  $('domain-stats').innerHTML = [
    ['Domain area', fmt(s.areaKm2 / 1e3, 'thousand km²')],
    ['Ice area (SIC > threshold)', fmt(s.iceAreaKm2 / 1e3, 'thousand km²')],
    ['Closed boundary', fmt(s.closedKm, 'km')],
    ['Open boundary', fmt(s.openKm, 'km')],
    ['Boundary rings (outer + islands)', s.rings],
  ].map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('');
}

for (const id of ['min-sic', 'margin', 'min-lat'])
  $(id).addEventListener('change', rebuildDomain);

for (const [id, layer] of [['show-sic', 'sic'], ['show-domain', 'domain'],
  ['show-boundary', 'boundary'], ['show-graticule', 'graticule']]) {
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
