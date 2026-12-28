// Entry point of the user interface: loads the data, builds domain -> mesh ->
// initial ice, and hands them to the model, which runs in a Web Worker
// (worker.js). Each snapshot the worker sends back is drawn on the map.

import { loadGrid, toLatLon, LAND } from '../geo/grid.js';
import { loadThickness } from '../geo/field.js';
import { buildDomain, contour } from '../geo/domain.js';
import { buildFunnel, funnelIce } from '../geo/idealized.js';
import { generateMesh } from '../mesh/generate.js';
import { initialIce } from '../model/init.js';
import { RHEOLOGIES, byId, paramValues } from '../rheology/index.js';
import { createMap } from '../render/map.js';
import { createWindControl } from './wind.js';
import { captureDefaults, readLink, applyInputs, makeLink } from './link.js';

const FILES = {
  domainSIC: 'data/sic_19980315.json',   // defines the domain and its boundaries
  initSIC: 'data/sic_20261101.json',     // initial concentration
  initSIT: 'data/sit_20261101.json',     // initial thickness
};
const $ = id => document.getElementById(id);
// usage statistics (Umami, see index.html): what is used, never settings or model data
const track = (name, data) => { try { window.umami?.track(name, data); } catch { /* blocked or offline */ } };
const PRIVACY = ' Visits are counted with Umami, without cookies or personal data.';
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
let rheology = byId('bbm');                         // the default
$('rheology').value = rheology.id;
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
  if (k) { rheologyValues[k] = Number(e.target.value); sendSettings(); }
});
$('rheology').addEventListener('change', e => {
  rheology = byId(e.target.value);
  track('rheology', { rheology: rheology.id });
  showRheology();
  restart();
});

// --- scheme (Numerics tab): ice on triangles, or on nodes (model/nodal.js) ---
// The nodal scheme has no internal stress yet: free drift only, and no stress or
// damage to show. The choices it replaces come back afterwards.
const NODAL_FIELDS = ['effective', 'concentration', 'speed', 'divergence', 'shear', 'none'];
const replaced = {};
function showScheme() {
  const nodal = $('scheme').value === 'nodes';
  for (const el of document.querySelectorAll('[data-scheme]')) el.hidden = el.dataset.scheme !== $('scheme').value;
  for (const o of $('rheology').options) o.disabled = nodal && o.value !== 'freedrift';
  for (const o of $('field').options) o.disabled = nodal && !NODAL_FIELDS.includes(o.value);
  $('remesh-angle').disabled = nodal;
  for (const [id, value] of [['rheology', 'freedrift'], ['field', 'concentration']]) {
    const el = $(id);
    if (nodal && el.selectedOptions[0].disabled) { replaced[id] = el.value; el.value = value; }
    else if (!nodal && replaced[id]) {
      if (el.value === value) el.value = replaced[id];
      delete replaced[id];
    }
  }
  rheology = byId($('rheology').value);
  showRheology();
}
$('scheme').addEventListener('change', () => {
  showScheme();
  map.layers.field = $('field').value;
  restart();
});

// --- settings from the address (link.js), before anything is built ----------
const defaults = captureDefaults({ rheology: rheology.id });
const link = readLink();
if (link.rheology && RHEOLOGIES.some(r => r.id === link.rheology)) {
  rheology = byId(link.rheology);
  $('rheology').value = rheology.id;
}
for (const [k, v] of Object.entries(link.params)) {
  const d = rheology.params[k];
  if (d) rheologyValues[k] = Math.min(d.max ?? Infinity, Math.max(d.min ?? -Infinity, v));
}
applyInputs(link.inputs);
showScheme();

// --- state ------------------------------------------------------------------
const map = createMap($('map'));
const LAYER_BOXES = [['show-sic', 'sic'], ['show-domain', 'domain'], ['show-arrows', 'arrows'],
  ['show-mesh', 'mesh'], ['show-boundary', 'boundary'], ['show-graticule', 'graticule']];
map.layers.field = $('field').value;
for (const [id, layer] of LAYER_BOXES) map.layers[layer] = $(id).checked;
let grid, sic0, sit0, domain, coast, mesh;
let running = false, ready = false;
let autorun = link.run;                 // link straight to a running model

const worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
worker.onmessage = ({ data: m }) => {
  if (m.type === 'snapshot') {
    ready = true;
    if (autorun) { autorun = false; run(); }
    requestAnimationFrame(() => { show(m.state, m.stats); worker.postMessage({ type: 'drawn' }); });
  } else if (m.type === 'error') {
    stop();
    $('map-note').textContent = `Model stopped: ${m.message}`;
  }
};
worker.onerror = e => { $('map-note').textContent = `Model worker failed: ${e.message}`; };

// setup (Mesh tab): the Arctic from satellite data, or an idealised funnel
const isFunnel = () => $('setup').value === 'funnel';
function showSetup() {
  for (const g of document.querySelectorAll('.setup-group')) g.hidden = g.dataset.setup !== $('setup').value;
  $('credit').textContent = (isFunnel()
    ? 'Idealised funnel: walls closed, top and nose open; ice placed at the start, no satellite data.'
    : arcticCredit) + PRIVACY;
}
let arcticCredit = '';

function rebuildDomain() {
  if (isFunnel()) {
    try {
      domain = buildFunnel({
        topWidth: num('funnel-top') * 1e3, height: num('funnel-height') * 1e3,
        noseLength: num('funnel-nose-length') * 1e3, noseWidth: num('funnel-nose-width') * 1e3,
        iceDepth: num('funnel-depth') * 1e3, conc: num('funnel-conc') / 100, thick: num('funnel-thick'),
      });
      $('map-note').textContent = '';
    } catch (err) {
      $('map-note').textContent = `Funnel: ${err.message}`;
      return;
    }
  } else {
    if (!grid) return;                          // data not loaded yet
    domain = buildDomain(grid, { minSIC: num('min-sic'), marginKm: num('margin'), minLat: num('min-lat') });
  }
  const s = domain.stats;
  $('domain-stats').innerHTML = list([
    ['Domain area', fmt(s.areaKm2 / 1e3, 'thousand km²')],
    [isFunnel() ? 'Initial ice area' : 'Ice area (SIC > threshold)', fmt(s.iceAreaKm2 / 1e3, 'thousand km²')],
    ['Closed boundary', fmt(s.closedKm, 'km')],
    ['Open boundary', fmt(s.openKm, 'km')],
    ['Boundary rings (outer + islands)', s.rings],
  ]);
  rebuildMesh();
}

function rebuildMesh() {
  mesh = generateMesh(domain, { h: num('resolution') * 1000, seed: num('seed') });
  map.setData(isFunnel() ? null : grid, domain, isFunnel() ? null : coast, mesh);
  const s = mesh.stats;
  $('mesh-stats').innerHTML = list([
    ['Nodes', fmt(s.nodes)],
    ['Triangles', fmt(s.triangles)],
    ['Edge length min / mean / max', `${fmt(s.edgeMinKm)} / ${fmt(s.edgeMeanKm)} / ${fmt(s.edgeMaxKm, 'km')}`],
    ['Smallest angle', `${fmt(s.minAngle, '', 1)}°`],
    ['Angles below 30°', fmt(s.below30Pct, '%', 2)],
    ['Mesh area', fmt(s.areaKm2 / 1e3, 'thousand km²')],
    ['√(mean triangle area), for strength', fmt(Math.sqrt(s.areaKm2 / s.triangles), 'km', 2)],
    ['Closed / open boundary', `${fmt(s.closedKm)} / ${fmt(s.openKm, 'km')}`],
    ['Small islands left out', s.islandsDropped],
  ]);
  restart();
}

function restart() {
  if (!mesh) return;
  stop();
  const ice = isFunnel() ? funnelIce(mesh, domain)
    : initialIce(mesh, sic0, sit0, { hMin: num('h-min'), sicFull: num('sic-full') });
  const { x, y, bnd, tri, edges, edgeType, rings, h } = mesh;
  worker.postMessage({
    type: 'init', mesh: { x, y, bnd, tri, edges, edgeType, rings, h }, ice,
    scheme: $('scheme').value, rheologyId: rheology.id, params: paramValues(rheology, rheologyValues),
  });
  sendSettings();
}

// --- threads (model/pool.js): need a cross-origin isolated page (coi-sw.js) ---
{
  const cores = navigator.hardwareConcurrency || 4;
  $('threads').max = cores;
  if (num('threads') > cores) $('threads').value = cores;
  $('threads-note').textContent = crossOriginIsolated
    ? `The elastic sub-steps (BBM) are shared between this many threads; this computer has ${cores} cores. `
      + 'Results differ from one thread only by rounding. Small meshes use one thread.'
    : 'This page is not cross-origin isolated, so the browser does not allow threads to share memory: '
      + 'the model runs on one thread. Reloading the page usually fixes it.';
}

// --- run controls (the model itself runs in the worker) ---------------------------
function sendSettings() {
  worker.postMessage({
    type: 'settings',
    forcing: { windSpeed: num('wind-speed'), windDir: num('wind-dir'),
      Ca: num('ca') * 1e-3, Cw: num('cw') * 1e-3, turn: num('turn') },
    params: paramValues(rheology, rheologyValues),
    dt: num('dt'), stepsPerFrame: num('steps-per-frame'), maxPile: num('max-pile'), threads: num('threads'),
    remeshOn: $('remesh-on').checked,
    remesh: { minEdge: num('remesh-min') / 100, maxEdge: num('remesh-max') / 100,
      minAngle: num('remesh-angle'), every: num('remesh-every') },
  });
}

function run() {
  if (running || !ready) return;
  running = true;
  track('run', { setup: $('setup').value, rheology: rheology.id });
  $('run').disabled = true; $('stop').disabled = false;
  worker.postMessage({ type: 'run' });
}
function stop() {
  running = false;
  $('run').disabled = false; $('stop').disabled = true;
  worker.postMessage({ type: 'stop' });
}

function show(state, s) {
  map.setModel(state);
  const days = s.time / 86400;
  $('clock').textContent = days < 2 ? `t = ${fmt(s.time / 3600, 'h')}` : `t = ${fmt(days, 'days', 1)}`;
  $('run-stats').innerHTML = list([
    ['Ice area', fmt(s.area / 1e12, 'million km²', 2)],
    ['Ice volume', fmt(s.volume / 1e12, 'thousand km³', 2)],
    ['Left through open boundary', fmt(s.exported.volume / 1e9, 'km³')],
    ['Largest effective thickness', fmt(s.hmax, 'm', 1)],
    ['Drift speed mean / max', `${fmt(s.vmean, '', 2)} / ${fmt(s.vmax, 'm/s', 2)}`],
    ['Nodes / triangles', `${fmt(s.nodes)} / ${fmt(s.triangles)}`],
    ...(s.substeps > 1 ? [['Sub-steps per time step / threads', `${fmt(s.substeps)} / ${fmt(s.threads)}`]] : []),
    ...(s.remeshing ? [
      ['Remeshing: collapses', fmt(s.remeshing.collapses)],
      ['splits / flips / trims', `${fmt(s.remeshing.splits)} / ${fmt(s.remeshing.flips)} / ${fmt(s.remeshing.trims)}`],
    ] : [                                       // nodal scheme
      ['Ice area lost to ridging', fmt(s.ridged / 1e12, 'million km²', 2)],
      ['Nodes added / removed', `${fmt(s.renoding.inserted)} / ${fmt(s.renoding.removed)}`],
    ]),
  ]);
}

$('run').addEventListener('click', run);
$('stop').addEventListener('click', stop);
$('restart').addEventListener('click', restart);

for (const id of ['min-sic', 'margin', 'min-lat', 'funnel-top', 'funnel-height', 'funnel-nose-length',
  'funnel-nose-width', 'funnel-depth', 'funnel-conc', 'funnel-thick']) $(id).addEventListener('change', rebuildDomain);
$('setup').addEventListener('change', () => {
  $('resolution').value = isFunnel() ? 5 : 20;  // each setup's usual resolution, km
  track('setup', { setup: $('setup').value });
  showSetup();
  map.reset();
  rebuildDomain();
});
for (const id of ['resolution', 'seed']) $(id).addEventListener('change', rebuildMesh);
for (const id of ['h-min', 'sic-full']) $(id).addEventListener('change', restart);
for (const id of ['wind-speed', 'wind-dir', 'ca', 'cw', 'turn', 'dt', 'steps-per-frame', 'max-pile', 'threads',
  'remesh-on', 'remesh-min', 'remesh-max', 'remesh-angle', 'remesh-every'])
  $(id).addEventListener('change', sendSettings);

$('field').addEventListener('change', e => { map.layers.field = e.target.value; map.draw(); });

// wind arrow below the tabs, kept in step with the Forcing tab inputs
const wind = createWindControl($('wind'), {
  max: 30,
  onChange(speed, dir) { $('wind-speed').value = speed; $('wind-dir').value = dir; sendSettings(); },
});
const syncWind = () => wind.set(num('wind-speed'), num('wind-dir'));
for (const id of ['wind-speed', 'wind-dir']) $(id).addEventListener('input', syncWind);
syncWind();
$('reset-view').addEventListener('click', () => map.reset());

// time on the page: the statistics measure a visit from its first to its last
// event, so send one every 2 minutes while the page is in view
setInterval(() => { if (document.visibilityState === 'visible') track('still-here'); }, 120e3);

// a different link typed or pasted into this tab: start again from it
addEventListener('hashchange', () => location.reload());

// Copy link: the current settings (those that differ from the defaults) in
// the address, also shown in the address bar
$('copy-link').addEventListener('click', async () => {
  const url = makeLink(defaults, rheology, rheologyValues), b = $('copy-link');
  track('copy-link');
  history.replaceState(null, '', url);
  let copied = false;
  try { await navigator.clipboard.writeText(url); copied = true; } catch { /* not allowed: show it instead */ }
  if (!copied) window.prompt('Copy this link:', url);
  b.textContent = copied ? 'Link copied' : 'Copy link';
  clearTimeout(b.timer);
  b.timer = setTimeout(() => { b.textContent = 'Copy link'; }, 2000);
});

// show or hide the control panel; remembered between visits
function showPanel(show) {
  document.body.classList.toggle('panel-hidden', !show);
  const t = $('panel-toggle');
  t.setAttribute('aria-expanded', String(show));
  t.title = show ? 'Hide the control panel' : 'Show the control panel';
  t.innerHTML = show ? '&rsaquo;' : '&lsaquo;';
  try { localStorage.setItem('corheology.panel', show ? 'shown' : 'hidden'); } catch { /* private mode */ }
}
// map overlays (legend, statistics, data sources) fold away on click; remembered
const OVERLAYS = ['key', 'run-stats', 'credit'];
let folded = [];
try { folded = JSON.parse(localStorage.getItem('corheology.folded') ?? '[]'); } catch { /* private mode */ }
for (const id of OVERLAYS) {
  const el = $(id);
  const set = f => {
    el.classList.toggle('collapsed', f);
    el.title = f ? `Show ${el.dataset.label.toLowerCase()}` : `Hide ${el.dataset.label.toLowerCase()}`;
  };
  set(folded.includes(id));
  el.addEventListener('click', () => {
    const f = !el.classList.contains('collapsed');
    set(f);
    folded = OVERLAYS.filter(k => $(k).classList.contains('collapsed'));
    try { localStorage.setItem('corheology.folded', JSON.stringify(folded)); } catch { /* private mode */ }
  });
}

$('panel-toggle').addEventListener('click', () => showPanel(document.body.classList.contains('panel-hidden')));
try { if (localStorage.getItem('corheology.panel') === 'hidden') showPanel(false); } catch { /* private mode */ }
for (const [id, layer] of LAYER_BOXES) {
  $(id).addEventListener('change', e => { map.layers[layer] = e.target.checked; map.draw(); });
}

// position under the cursor
$('map').addEventListener('mousemove', e => {
  const r = e.currentTarget.getBoundingClientRect();
  const [x, y] = map.toModel(e.clientX - r.left, e.clientY - r.top);
  if (isFunnel()) {
    $('probe').textContent = mesh ? `x ${fmt(x / 1e3, 'km')}, y ${fmt(y / 1e3, 'km')} · ${mesh.inside(x, y) ? 'in domain' : 'outside domain'}` : '';
    return;
  }
  if (!grid) return;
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
showSetup();
if (isFunnel()) rebuildDomain();                // needs no data
try {
  [grid, sic0, sit0] = await Promise.all([
    loadGrid(FILES.domainSIC), loadGrid(FILES.initSIC), loadThickness(FILES.initSIT),
  ]);
  coast = contour(Uint8Array.from(grid.sic, v => v === LAND), grid.nx, grid.ny, grid);
  arcticCredit = `Domain: OSI SAF SIC CDR ${grid.date}. Initial ice: OSI SAF SIC ICDR (AMSR) ${sic0.date}, ` +
    `AWI CS2SMOS thickness ${sit0.period}. SIC copyright EUMETSAT.`;
  $('init-source').textContent = `Concentration: OSI SAF ${sic0.date}. Thickness: CS2SMOS ${sit0.period}.`;
  showSetup();
  if (!isFunnel()) { $('map-note').textContent = ''; rebuildDomain(); }
} catch (err) {
  if (!isFunnel()) $('map-note').textContent = `Could not load data: ${err.message}`;
  console.error(err);
}
