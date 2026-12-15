// The sub-step loop of one model time step, run by one thread over its share
// of the mesh (the serial model is the case of one thread with all of it):
//
//   for each sub-step:
//     strain rate -> rheology stress -> nodal internal force   (my triangles)
//     [wait for all threads]
//     sum the threads' forces, solve node velocities,
//     add them to the step's velocity sum                      (my nodes)
//     [wait for all threads]
//
// Each thread owns a contiguous range of triangles and a contiguous range of
// nodes. Nodes and triangles are numbered along a space-filling curve
// (mesh/order.js), so a range of triangles is a compact patch of the map and
// touches a narrow range of nodes. Triangles at the edge of a patch share
// nodes with the next patch, so each thread adds its forces into its own
// buffer, and the node pass adds the buffers up, in a fixed order: for a
// given number of threads the results are reproducible; they differ from one
// thread only by rounding.
//
// The rheology sees its triangles as views (subarrays) of the model arrays,
// with ctx.ne the number of triangles in the range, so its stress() and
// prepare() are the same functions as in the serial model.
//
// job: plain data, shared between threads (SharedArrayBuffers) when K > 1
//   K                  number of threads
//   eSplit, nSplit     Int32Array(K + 1): triangle and node ranges per thread
//   tri, nx, ny, area  mesh (see numerics/fem.js), size mean edge length per
//                      triangle
//   c, h               concentration, effective thickness
//   um, vm             per node: sum of the sub-step velocities (zeroed by
//                      the caller; it divides by nsub)
//   u, v, mass, rarea, cor, fixed, fx, fy     per node (see physics/momentum.js)
//   exx, eyy, exy, sxx, syy, sxy               per triangle work arrays
//   state              the rheology's per-triangle memory
//   params, forcing, dx, res (mesh resolution, see model.js), dt (full model
//   step), nsub (number of sub-steps)
//   part, span, ctl    K > 1: per-thread forces, node span per thread, barrier

import { strainRate, internalForce } from '../numerics/fem.js';
import { solveVelocity } from '../physics/momentum.js';

// Ranges of triangles with about the same work each (open water is cheap),
// and of nodes with the same number each.
export function splitWork(job, K) {
  const ne = job.c.length, nn = job.u.length, c = job.c;
  const eSplit = new Int32Array(K + 1), nSplit = new Int32Array(K + 1);
  let total = 0;
  for (let e = 0; e < ne; e++) total += c[e] > 0 ? 4 : 1;
  let acc = 0, k = 1;
  for (let e = 0; e < ne && k < K; e++) {
    acc += c[e] > 0 ? 4 : 1;
    while (k < K && acc >= total * k / K) eSplit[k++] = e + 1;
  }
  while (k < K) eSplit[k++] = ne;
  eSplit[K] = ne;
  for (let j = 0; j <= K; j++) nSplit[j] = Math.floor(nn * j / K);
  job.eSplit = eSplit; job.nSplit = nSplit;
}

// Wait until all K threads arrive. ctl (Int32Array): [0] arrivals, [1] round,
// [2] error flag: a thread that fails sets it, so that the others stop
// waiting and fail too instead of hanging.
export function barrier(ctl, K) {
  const round = Atomics.load(ctl, 1);
  if (Atomics.add(ctl, 0, 1) === K - 1) {
    Atomics.store(ctl, 0, 0);
    Atomics.add(ctl, 1, 1);
    Atomics.notify(ctl, 1);
    return;
  }
  for (let spin = 0; Atomics.load(ctl, 1) === round; spin++) {
    if (Atomics.load(ctl, 2)) throw new Error('another model thread failed');
    if (spin > 2000) Atomics.wait(ctl, 1, round, 100);   // sleep, wake on notify
  }
}

export function fail(ctl) {
  Atomics.store(ctl, 2, 1);
  Atomics.notify(ctl, 1);
}

// Run all sub-steps for thread `id`. rh: the rheology; work: this thread's
// scratch memory for rh.prepare (kept between steps).
export function runSubsteps(job, id, rh, work) {
  const { K, tri, u, v, forcing, nsub } = job;
  const nn = u.length, dts = job.dt / nsub;
  const e0 = job.eSplit[id], e1 = job.eSplit[id + 1];
  const n0 = job.nSplit[id], n1 = job.nSplit[id + 1];
  const E = a => a.subarray(e0, e1), E3 = a => a.subarray(3 * e0, 3 * e1), N = a => a.subarray(n0, n1);

  const myTri = E3(tri), g = { area: E(job.area), nx: E3(job.nx), ny: E3(job.ny) };
  const state = {};
  for (const k of Object.keys(job.state)) state[k] = E(job.state[k]);
  const ctx = {
    ne: e1 - e0, dt: job.dt, dx: job.dx, res: job.res, p: job.params, state, h: E(job.h), c: E(job.c),
    area: g.area, size: E(job.size), work,
    exx: E(job.exx), eyy: E(job.eyy), exy: E(job.exy), sxx: E(job.sxx), syy: E(job.syy), sxy: E(job.sxy),
  };
  if (rh.prepare) rh.prepare(ctx);                  // per-step terms, fixed during sub-steps
  ctx.dt = dts;

  // where this thread's forces go, and which node indices they touch
  let fx = job.fx, fy = job.fy, lo = 0, hi = nn - 1;
  const from = [];                                  // threads whose forces reach my nodes
  if (K > 1) {
    fx = job.part.subarray(2 * nn * id, 2 * nn * id + nn);
    fy = job.part.subarray(2 * nn * id + nn, 2 * nn * (id + 1));
    lo = nn; hi = -1;
    for (let q = 0; q < myTri.length; q++) { const i = myTri[q]; if (i < lo) lo = i; if (i > hi) hi = i; }
    job.span[2 * id] = lo; job.span[2 * id + 1] = hi;
    barrier(job.ctl, K);
    for (let k = 0; k < K; k++) {
      const a = job.span[2 * k], b = job.span[2 * k + 1];
      if (a <= b && a < n1 && b >= n0) from.push(k, Math.max(a, n0), Math.min(b, n1 - 1));
    }
  }
  const nodes = { u: N(u), v: N(v), mass: N(job.mass), rarea: N(job.rarea),
    fx: N(job.fx), fy: N(job.fy), cor: N(job.cor), fixed: N(job.fixed) };
  const part = job.part, Fx = job.fx, Fy = job.fy, um = job.um, vm = job.vm;

  for (let s = 0; s < nsub; s++) {
    strainRate(u, v, myTri, g, ctx.exx, ctx.eyy, ctx.exy);
    rh.stress(ctx);
    if (lo <= hi) { fx.fill(0, lo, hi + 1); fy.fill(0, lo, hi + 1); }
    internalForce(myTri, g, ctx.h, ctx.sxx, ctx.syy, ctx.sxy, fx, fy);
    if (K > 1) {
      barrier(job.ctl, K);
      Fx.fill(0, n0, n1); Fy.fill(0, n0, n1);
      for (let j = 0; j < from.length; j += 3) {
        const ox = 2 * nn * from[j], oy = ox + nn, a = from[j + 1], b = from[j + 2];
        for (let i = a; i <= b; i++) { Fx[i] += part[ox + i]; Fy[i] += part[oy + i]; }
      }
    }
    solveVelocity(nodes, forcing, dts);
    for (let i = n0; i < n1; i++) { um[i] += u[i]; vm[i] += v[i]; }
    if (K > 1) barrier(job.ctl, K);
  }
}
