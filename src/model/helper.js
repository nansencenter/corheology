// A helper thread of the pool (pool.js): runs its share of the sub-steps
// (substep.js, nodalsteps.js) whenever the model thread sends a step. Browser
// module worker or Node worker_threads worker.

import { runSubsteps, fail } from './substep.js';
import { runSubsteps as runNodalSubsteps } from './nodalsteps.js';
import { RHEOLOGIES } from '../rheology/index.js';

const IS_NODE = typeof process !== 'undefined' && !!process.versions?.node && typeof self === 'undefined';
const port = IS_NODE ? (await import('node:worker_threads')).parentPort : null;
const post = m => (IS_NODE ? port.postMessage(m) : self.postMessage(m));
const work = {};                                    // the rheology's scratch memory (prepare)

function onStep(m) {
  if (m.type !== 'step') return;
  try {
    const rh = RHEOLOGIES.find(r => r.id === m.job.rheologyId);
    if (!rh) throw new Error(`unknown rheology ${m.job.rheologyId}`);
    (m.job.nodal ? runNodalSubsteps : runSubsteps)(m.job, m.id, rh, work);
  } catch (err) {
    fail(m.job.ctl);
    post({ type: 'error', message: err.message });
  }
}

if (IS_NODE) port.on('message', onStep);
else self.onmessage = e => onStep(e.data);
post({ type: 'ready' });
