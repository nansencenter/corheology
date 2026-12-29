// A pool of threads for the sub-steps (see substep.js, and nodalsteps.js for the
// nodal scheme): the thread that runs the model takes part as thread 0, and K − 1
// helper workers (helper.js) do the rest. Works in the browser (Web Workers) and
// in Node (worker_threads).
//
// The threads share memory (SharedArrayBuffer). Browsers allow that only on
// "cross-origin isolated" pages (see coi-sw.js); elsewhere canShare() is false
// and the model runs on one thread.
//
//   const pool = await createPool(4);     // null if threads are not available
//   model.setPool(pool);
//   ...
//   pool.close();

import { runSubsteps, splitWork, fail } from './substep.js';
import { runSubsteps as runNodalSubsteps } from './nodalsteps.js';

const IS_NODE = typeof process !== 'undefined' && !!process.versions?.node && typeof window === 'undefined';

export function canShare() {
  return typeof SharedArrayBuffer !== 'undefined' && (IS_NODE || globalThis.crossOriginIsolated === true);
}

// Copy of a typed array in shared memory (the array itself if it already is).
export function shared(a) {
  if (a.buffer instanceof SharedArrayBuffer) return a;
  const b = new a.constructor(new SharedArrayBuffer(Math.max(a.byteLength, a.BYTES_PER_ELEMENT)), 0, a.length);
  b.set(a);
  return b;
}

// Memory for the work arrays of a step, used again in the next one:
//   clear(share)    start a new step. share: can other threads use the arrays?
//   take(Type, n)   a typed array of n zeros, cut from one large block
// Large arrays made one by one all start at the same place of a memory page, and push each
// other out of the processor's cache: loops that use many of them can be 10 times slower. Here
// each array starts a little further on in its page than the one before.
export function createStore() {
  const PAGE = 16384, SHIFT = 1088;             // bytes
  let block = new ArrayBuffer(0), used = 0;
  return {
    clear(share) {
      const Buffer = share ? SharedArrayBuffer : ArrayBuffer;
      if (!(block instanceof Buffer) || used > block.byteLength) block = new Buffer(Math.ceil(1.2 * used));
      used = 0;
    },
    take(Type, n) {
      const at = used, bytes = n * Type.BYTES_PER_ELEMENT;
      used += Math.ceil(bytes / PAGE) * PAGE + SHIFT;
      if (used <= block.byteLength) return new Type(block, at, n).fill(0);
      // the block is too small: it will be large enough in the next step
      return new Type(new block.constructor(at % PAGE + bytes + 8), at % PAGE, n);
    },
  };
}

export async function createPool(K, { timeout = 20000 } = {}) {
  K = Math.floor(K);
  if (!(K > 1) || !canShare()) return null;
  const url = new URL('./helper.js', import.meta.url);
  const NodeWorker = IS_NODE ? (await import('node:worker_threads')).Worker : null;
  const helpers = [];
  const ready = [];
  for (let k = 1; k < K; k++) {
    const w = IS_NODE ? new NodeWorker(url) : new Worker(url, { type: 'module' });
    const on = (type, fn) => (IS_NODE ? w.on(type, fn) : w.addEventListener(type, e => fn(e.data ?? e)));
    ready.push(new Promise((resolve, reject) => {
      on('message', m => { if (m.type === 'ready') resolve(); else if (m.type === 'error') pool.lastError = m.message; });
      on('error', e => reject(e instanceof Error ? e : new Error(e.message ?? 'helper failed to start')));
    }));
    if (IS_NODE) w.unref();                     // do not keep Node alive
    helpers.push(w);
  }
  const ctl = new Int32Array(new SharedArrayBuffer(12));
  const span = new Int32Array(new SharedArrayBuffer(8 * K));
  let part = new Float64Array(new SharedArrayBuffer(8));
  const pool = {
    K, broken: false, lastError: null,
    // Run the sub-steps of `job` (see substep.js; nodalsteps.js if job.nodal) on all threads;
    // returns when all are done. Every typed array in job must be in shared memory.
    run(job, rh, work) {
      if (pool.broken) throw new Error('thread pool is broken');
      Object.assign(job, { K, ctl });
      if (!job.nodal) {
        const nn = job.u.length;
        if (part.length < 2 * nn * K) part = new Float64Array(new SharedArrayBuffer(8 * Math.ceil(2.5 * nn * K)));
        Object.assign(job, { part, span });
        splitWork(job, K);
      }
      try {
        const msg = { type: 'step', job };
        for (let k = 1; k < K; k++) { msg.id = k; helpers[k - 1].postMessage(msg); }
        (job.nodal ? runNodalSubsteps : runSubsteps)(job, 0, rh, work);
      } catch (err) {
        fail(ctl);
        pool.close();
        throw pool.lastError ? new Error(`${err.message}: ${pool.lastError}`) : err;
      }
    },
    close() { for (const w of helpers) w.terminate(); pool.broken = true; },
  };
  let timer;
  try {
    await Promise.race([Promise.all(ready),
      new Promise((_, reject) => { timer = setTimeout(() => reject(new Error('helpers did not start')), timeout); })]);
  } catch (err) {
    pool.close();
    console.warn('corheology: running on one thread:', err.message);
    return null;
  } finally { clearTimeout(timer); }
  return pool;
}
