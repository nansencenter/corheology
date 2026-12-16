// Settings in the page address, to share a run as a link:
//
//   https://…/corheology/#rheology=bbm&heal=15&wind-speed=8&run
//
// Only settings that differ from the defaults are written. Keys are the ids
// of the control-panel inputs, and the parameter names of the rheology
// (see its `params`). The part after # never reaches the server, so this
// works on a static host (GitHub Pages). Unknown keys and invalid values
// are ignored, so old links keep working when settings change. `run` starts
// the model as soon as it is ready.

const SKIP = new Set(['threads']);        // depends on the computer, not the run

// the panel's own inputs (not the rheology parameters, built per rheology)
function panelInputs() {
  return [...document.querySelectorAll('#panel input[id], #panel select[id]')]
    .filter(el => !el.dataset.param && !SKIP.has(el.id));
}

const valueOf = el => (el.type === 'checkbox' ? (el.checked ? '1' : '0') : el.value);

// Default values, read once from the page before any link is applied.
// defaults: { id: value } for inputs whose default the page script sets itself
// (as the rheology select).
export function captureDefaults(extra = {}) {
  const d = {};
  for (const el of panelInputs()) {
    if (el.type === 'checkbox') d[el.id] = el.defaultChecked ? '1' : '0';
    else if (el.tagName === 'SELECT') d[el.id] = [...el.options].find(o => o.defaultSelected)?.value ?? el.options[0]?.value;
    else d[el.id] = el.defaultValue;
  }
  return Object.assign(d, extra);
}

// Read the address: { inputs: { id: value }, params: { name: number }, rheology, run }
export function readLink(hash = location.hash) {
  const q = new URLSearchParams(hash.replace(/^#/, ''));
  const out = { inputs: {}, params: {}, rheology: null, run: q.has('run') };
  const ids = new Set(panelInputs().map(el => el.id));
  for (const [k, v] of q) {
    if (k === 'run' || SKIP.has(k)) continue;
    if (k === 'rheology') out.rheology = v;
    else if (ids.has(k)) out.inputs[k] = v;
    else if (v.trim() !== '' && Number.isFinite(Number(v))) out.params[k] = Number(v);
  }
  return out;
}

// Put values into the panel inputs; returns the ids that were set.
export function applyInputs(values) {
  const set = [];
  for (const el of panelInputs()) {
    if (!(el.id in values) || el.id === 'rheology') continue;
    const v = values[el.id];
    if (el.type === 'checkbox') {
      if (v !== '0' && v !== '1') continue;
      el.checked = v === '1';
    } else if (el.tagName === 'SELECT') {
      if (![...el.options].some(o => o.value === v)) continue;
      el.value = v;
    } else {
      if (v.trim() === '' || !Number.isFinite(Number(v))) continue;
      const min = el.min === '' ? -Infinity : Number(el.min), max = el.max === '' ? Infinity : Number(el.max);
      el.value = String(Math.min(max, Math.max(min, Number(v))));
    }
    set.push(el.id);
  }
  return set;
}

// The address of the page with the current settings.
// rheology: the rheology object; values: its parameter values that the user set
export function makeLink(defaults, rheology, values) {
  const q = new URLSearchParams();
  if (rheology.id !== defaults.rheology) q.set('rheology', rheology.id);
  for (const [k, d] of Object.entries(rheology.params))
    if (k in values && values[k] !== d.value) q.set(k, String(values[k]));
  for (const el of panelInputs()) {
    if (el.id === 'rheology') continue;
    const v = valueOf(el);
    if (v !== defaults[el.id]) q.set(el.id, v);
  }
  const hash = q.toString();
  return location.origin + location.pathname + (hash ? '#' + hash : '');
}
