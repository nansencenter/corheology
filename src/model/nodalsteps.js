// The sub-steps of one time step of the nodal scheme (nodal.js), run by one thread for its
// share of the ice. The counterpart of substep.js:
//
//   for each sub-step:
//     strain rate -> rheology -> stress                              (my cells)
//     [wait for all threads]
//     force on the nodes -> momentum equation -> velocity            (my nodes)
//     [wait for all threads]
//
// Only nodes with ice take part. They are numbered 0, 1, … in the order of the model, along
// a space-filling curve (mesh/order.js), so a range of them is a compact patch of the map.
// Each thread has a range of the same length. It reads the velocities and the stress next to
// its patch too, but writes only its own. It adds up the forces in the same order as one thread
// (see numerics/cells.js), so the results do not depend on the number of threads at all.
//
// The rheology gets views of the arrays, for the range of the thread, as in the element scheme.
//
// job: plain data, shared between threads (in shared memory) when K > 1
//   K                    number of threads
//   op                   strain rate and force as sums over neighbours (numerics/cells.js)
//   us, vs               velocities of the nodes
//   u, v, sum            sums of the velocities of the sub-steps so far, without the last one, and
//                        their gradients in the cells (the displacement, for the damping); zero
//                        at the start
//   mass, rarea, cor, fixed          per node, see physics/momentum.js
//   c, h, area, size, state          per cell, for the rheology
//   exx, eyy, exy, sxx, syy, sxy     per cell: strain rate and stress
//   params, forcing, dx, res, dt (full step), nsub (number of sub-steps), rheologyId
//   given                true if the velocities are given and stay as they are (for tests)
//   ctl                  K > 1: barrier (substep.js)

import { cellStrainRate, cellForce, actingCells } from '../numerics/cells.js';
import { solveVelocity } from '../physics/momentum.js';
import { barrier } from './substep.js';

// Run all sub-steps for thread `id`. rh: the rheology; work: this thread's scratch memory
// for rh.prepare (kept between steps).
export function runSubsteps(job, id, rh, work) {
  const { K, op, us, vs, u, v, sum, exx, eyy, exy, sxx, syy, sxy, forcing, nsub } = job;
  const m = us.length, dt = job.dt / nsub;
  const from = Math.floor(m * id / K), to = Math.floor(m * (id + 1) / K), mine = a => a.subarray(from, to);

  const state = {};
  for (const k of Object.keys(job.state)) state[k] = mine(job.state[k]);
  const ctx = {
    ne: to - from, dt: job.dt, dx: job.dx, res: job.res, p: job.params, state, work,
    c: mine(job.c), h: mine(job.h), area: mine(job.area), size: mine(job.size),
    exx: mine(exx), eyy: mine(eyy), exy: mine(exy), sxx: mine(sxx), syy: mine(syy), sxy: mine(sxy),
  };
  if (rh.prepare) rh.prepare(ctx);                    // terms that stay fixed during the sub-steps
  ctx.dt = dt;

  const cells = actingCells(op, from, to), fx = new Float64Array(m), fy = new Float64Array(m);
  const nodes = {
    u: mine(us), v: mine(vs), mass: mine(job.mass), rarea: mine(job.rarea), cor: mine(job.cor), fixed: mine(job.fixed),
    fx: mine(fx), fy: mine(fy), newDrag: nsub === 1,
  };

  for (let k = 0; k < nsub; k++) {
    // the displacement does not include the first velocity: it is still that of the last step
    if (k > 0) for (let i = from; i < to; i++) { u[i] += us[i]; v[i] += vs[i]; }
    cellStrainRate(op, us, vs, exx, eyy, exy, k > 0 ? sum : null, from, to);
    rh.stress(ctx);
    if (K > 1) barrier(job.ctl, K);
    fx.fill(0, from, to); fy.fill(0, from, to);       // the forces on nodes of other threads are not used
    cellForce(op, sxx, syy, sxy, u, v, sum, fx, fy, cells);
    if (!job.given) solveVelocity(nodes, forcing, dt);
    if (K > 1) barrier(job.ctl, K);
  }
}
