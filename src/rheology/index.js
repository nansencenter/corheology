// Registry of rheologies. To add one: create a file next to this one
// (start from _template.js) and add it to the list below.
import freedrift from './freedrift.js';
import bbm from './bbm.js';

export const RHEOLOGIES = [freedrift, bbm];

export const byId = id => RHEOLOGIES.find(r => r.id === id) ?? RHEOLOGIES[0];

// parameter values by name from the defaults, overridden by `values`
export function paramValues(rheology, values = {}) {
  return Object.fromEntries(Object.entries(rheology.params)
    .map(([k, d]) => [k, values[k] ?? d.value]));
}
