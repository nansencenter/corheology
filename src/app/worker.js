// Runs the model off the main thread, so drawing and computing overlap and the
// page stays responsive at any mesh size.
//
// Messages in (from main.js):
//   { type: 'init', mesh, ice, scheme, rheologyId, params }   build a new model;
//                      scheme: 'elements' (model/model.js) or 'nodes' (model/nodal.js)
//   { type: 'settings', forcing, params, dt, stepsPerFrame, maxPile, remeshOn, remesh, threads,
//                       damageAt, evenOut }            update, also while running
//   { type: 'run' } / { type: 'stop' }
//   { type: 'drawn' }   main has drawn the last snapshot; send the next when ready
// Messages out:
//   { type: 'snapshot', state: { x, y, u, v, tri, c, h }, stats, running }
//   { type: 'error', message }

import { createModel } from '../model/model.js';
import { createNodalModel } from '../model/nodal.js';
import { makeInsideTest } from '../mesh/generate.js';
import { byId } from '../rheology/index.js';
import { createPool } from '../model/pool.js';

let model, settings, running = false, waitingForDraw = false, pending = false;

// Thread pool for the sub-steps, kept across models; rebuilt when the
// number of threads changes. Without shared memory createPool gives null.
let pool = null, poolWanted = 1;
async function setThreads(n) {
  n = Math.max(1, Math.floor(n || 1));
  if (n === poolWanted) return;
  poolWanted = n;
  pool?.close(); pool = null;
  model?.setPool(null);
  const p = n > 1 ? await createPool(n) : null;
  if (poolWanted !== n) { p?.close(); return; }      // changed again meanwhile
  pool = p;
  model?.setPool(pool);
}

function snapshot() {
  const s = model.state;
  const state = {
    x: s.x.slice(), y: s.y.slice(), u: s.u.slice(), v: s.v.slice(),
    tri: s.tri.slice(), c: s.c.slice(), h: s.h.slice(),
    ...model.fields(),                       // div, shear, sN, tau (and d): see model.js;
                                             // nodal scheme: also the cells and edges, see nodal.js
  };
  waitingForDraw = true; pending = false;
  const buffers = arrays => Object.values(arrays).flatMap(a => a.buffer ?? buffers(a));
  postMessage({ type: 'snapshot', state, stats: model.stats(), running }, buffers(state));
}

function loop() {
  if (!running) return;
  try {
    const { forcing, params, dt, stepsPerFrame } = settings;
    const t0 = performance.now();
    for (let k = 0; k < stepsPerFrame; k++) {
      model.step(dt, forcing, params);
      if (performance.now() - t0 > 200) break; // stay responsive to messages
    }
  } catch (err) {
    running = false;
    postMessage({ type: 'error', message: err.message });
    return;
  }
  // computed the next frame; hand it over now, or as soon as the last one is drawn
  if (waitingForDraw) pending = true;
  else { snapshot(); setTimeout(loop, 0); }
}

onmessage = ({ data: m }) => {
  if (m.type === 'init') {
    running = false;
    const mesh = { ...m.mesh, inside: makeInsideTest(m.mesh.rings, m.mesh.h / 4) };
    const create = m.scheme === 'nodes' ? createNodalModel : createModel;
    model = create(mesh, m.ice, mesh.inside, byId(m.rheologyId), { params: m.params, h: mesh.h });
    if (settings) model.setOptions(settings);
    if (pool && !pool.broken) model.setPool(pool);
    waitingForDraw = false;
    snapshot();
  } else if (m.type === 'settings') {
    settings = m;
    model?.setOptions(m);
    if (pool?.broken) poolWanted = 0;                 // a thread failed: start a new pool
    setThreads(m.threads);
  } else if (m.type === 'run') {
    if (running || !model) return;
    running = true;
    if (!waitingForDraw) setTimeout(loop, 0); else pending = true;
  } else if (m.type === 'stop') {
    running = false;
  } else if (m.type === 'drawn') {
    waitingForDraw = false;
    if (pending) { snapshot(); if (running) setTimeout(loop, 0); }
  }
};
