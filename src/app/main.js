// Entry point of the user interface: loads the data, builds domain -> mesh ->
// initial ice -> model, runs the model and draws it as it computes.

import { loadGrid, toLatLon, LAND } from '../geo/grid.js';
import { loadThickness } from '../geo/field.js';
import { buildDomain, contour } from '../geo/domain.js';
import { generateMesh } from '../mesh/generate.js';
import { initialIce } from '../model/init.js';
import { createModel } from '../model/model.js';
import { RHEOLOGIES, byId, paramValues } from '../rheology/index.js';
import { createMap } from '../render/map.js';

const FILES = {
  domainSIC: 'data/sic_19980315.json',   // defines the domain and its boundaries
  initSIC: 'data/sic_20261101.json',     // initial concentration
  initSIT: 'data/sit_20261101.json',     // initial thickness
};
const $ = id => document.getElementById(id);
const num = id => Number($(id).value);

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

const fmt = (v, unit = '', d = 0) =>
  `${v.toLocaleString('en', { minimumFractionDigits: d, maximumFractionDigits: d })} ${unit}`.trim();
const list = rows => rows.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join('');

// --- rheology tab, built from the registry ----------------------------------
$('rheology').innerHTML = RHEOLOGIES.map(r => `<option value="${r.id}">${r.name}</option>`).join('');
let rheology = RHEOLOGIES[0];
const rheologyValues = {};

function showRheology() {
  $('rheology-about').textContent = rheology.description + (rheology.reference ? ` ${rheology.reference}` : '');
  const entries = Object.entries(rheology.params);
  $('rheology-params').innerHTML = entries.length
    ? entries.map(([k, d]) => `<label for="rp-${k}">${d.label}${d.unit ? `, ${d.unit}` : ''}</label>
        <input id="rp-${k}" data-param="${k}" type="number" value="${rheologyValues[k] ?? d.value}"
          min="${d.min ?? ''}" max="${d.max ?? ''}" step="${d.step ?? 'any'}">`).join('')
    : '<p class="hint">No parameters.</p>';
}
$('rheology-params').addEventListener('change', e => {
  const k = e.target.dataset.param;
  if (k) rheologyValues[k] = Number(e.target.value);
});
$('rheology').addEventListener('change', e => {
  rheology = byId(e.target.value);
  showRheology();
  restart();
});
showRheology();

// --- state ------------------------------------------------------------------
const map = createMap($('map'));
let grid, sic0, sit0, domain, coast, mesh, model;
let running = false;

function rebuildDomain() {
  domain = buildDomain(grid, { minSIC: num('min-sic'), marginKm: num('margin'), minLat: num('min-lat') });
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
  mesh = generateMesh(domain, { h: num('resolution') * 1000, seed: num('seed') });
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
  restart();
}

function restart() {
  if (!mesh) return;
  stop();
  const ice = initialIce(mesh, sic0, sit0, { hMin: num('h-min') });
  model = createModel(mesh, ice, mesh.inside, rheology, {
    params: paramValues(rheology, rheologyValues),
    minAreaFrac: num('min-area') / 100,
  });
  show();
}

// --- run loop -----------------------------------------------------------------
const forcing = () => ({ windSpeed: num('wind-speed'), windDir: num('wind-dir'), Ca: num('ca'), Cw: num('cw') });

function frame() {
  if (!running) return;
  const t0 = performance.now();
  const f = forcing(), p = paramValues(rheology, rheologyValues), dt = num('dt');
  for (let k = 0; k < num('steps-per-frame'); k++) {
    model.step(dt, f, p);
    if (performance.now() - t0 > 40) break; // keep the page responsive
  }
  show();
  requestAnimationFrame(frame);
}

function run() {
  if (running || !model) return;
  running = true;
  $('run').disabled = true; $('stop').disabled = false;
  requestAnimationFrame(frame);
}
function stop() {
  running = false;
  $('run').disabled = false; $('stop').disabled = true;
}

function show() {
  map.setModel(model.state);
  const s = model.stats();
  const days = s.time / 86400;
  $('clock').textContent = days < 2 ? `t = ${fmt(s.time / 3600, 'h')}` : `t = ${fmt(days, 'days', 1)}`;
  $('run-stats').innerHTML = list([
    ['Ice area', fmt(s.area / 1e12, 'million km²', 2)],
    ['Ice volume', fmt(s.volume / 1e12, 'thousand km³', 2)],
    ['Left through open boundary', fmt(s.exported.volume / 1e9, 'km³')],
    ['Thickest ice', fmt(s.hmax, 'm', 1)],
    ['Drift speed mean / max', `${fmt(s.vmean, '', 2)} / ${fmt(s.vmax, 'm/s', 2)}`],
  ]);
}

$('run').addEventListener('click', run);
$('stop').addEventListener('click', stop);
$('restart').addEventListener('click', restart);

for (const id of ['min-sic', 'margin', 'min-lat']) $(id).addEventListener('change', rebuildDomain);
for (const id of ['resolution', 'seed']) $(id).addEventListener('change', rebuildMesh);
for (const id of ['h-min', 'min-area']) $(id).addEventListener('change', restart);

$('field').addEventListener('change', e => { map.layers.field = e.target.value; map.draw(); });
for (const [id, layer] of [['show-sic', 'sic'], ['show-domain', 'domain'], ['show-arrows', 'arrows'],
  ['show-mesh', 'mesh'], ['show-boundary', 'boundary'], ['show-graticule', 'graticule']]) {
  $(id).addEventListener('change', e => { map.layers[layer] = e.target.checked; map.draw(); });
}

// position under the cursor
$('map').addEventListener('mousemove', e => {
  if (!grid) return;
  const r = e.currentTarget.getBoundingClientRect();
  const [x, y] = map.toModel(e.clientX - r.left, e.clientY - r.top);
  const [fi, fj] = grid.ij(x, y);
  const i = Math.round(fi), j = Math.round(fj);
  if (i < 0 || j < 0 || i >= grid.nx || j >= grid.ny) { $('probe').textContent = ''; return; }
  const k = j * grid.nx + i;
  const [lat, lon] = toLatLon(x, y);
  const what = grid.sic[k] === LAND ? 'land' : domain.mask[k] ? 'in domain' : 'outside domain';
  $('probe').textContent =
    `${lat.toFixed(1)}°N ${Math.abs(lon).toFixed(1)}°${lon >= 0 ? 'E' : 'W'} · ${what}`;
});
$('map').addEventListener('mouseleave', () => { $('probe').textContent = ''; });

// --- load data ------------------------------------------------------------------
try {
  [grid, sic0, sit0] = await Promise.all([
    loadGrid(FILES.domainSIC), loadGrid(FILES.initSIC), loadThickness(FILES.initSIT),
  ]);
  coast = contour(Uint8Array.from(grid.sic, v => v === LAND), grid.nx, grid.ny, grid);
  $('map-note').textContent = '';
  $('credit').textContent = `Domain: OSI SAF SIC CDR ${grid.date}. Initial ice: OSI SAF SIC ICDR (AMSR) ${sic0.date}, ` +
    `AWI CS2SMOS thickness ${sit0.period}. SIC copyright EUMETSAT.`;
  $('init-source').textContent = `Concentration: OSI SAF ${sic0.date}. Thickness: CS2SMOS ${sit0.period}.`;
  rebuildDomain();
  if (location.hash === '#run') run(); // link straight to a running model
} catch (err) {
  $('map-note').textContent = `Could not load data: ${err.message}`;
  console.error(err);
}
