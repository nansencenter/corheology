// The sub-steps of one time step of the nodal scheme (nodal.js), run by one thread for its
// share of the ice. The counterpart of substep.js. Stress belongs to the edges between
// neighbouring cells (numerics/edges.js), damage to the cells:
//
//   for each sub-step:
//     strain rate -> rheology -> stress                              (my edges)
//     [wait for all threads]
//     mean stress of the cell's edges -> rheology -> damage          (my cells)
//     [wait for all threads]
//     stress that is left after the damage                           (my edges)
//     [wait for all threads]
//     force on the nodes -> momentum equation -> velocity            (my nodes)
//     [wait for all threads]
//
// Where the stress is too high, the damage of a cell grows, and its stress falls by a factor, `keep`.
// The stress of an edge falls by the mean factor of its two cells. Then `held`, a mean stress in Pa (negative: pressure),
// is added, again the mean of the two cells: the pressure that breaking ice keeps or gains.
// Without damage in the cells, the second and the third part are left out, and all the memory of the
// rheology belongs to the edges: for a rheology without `cellDamage` (see rheology/_template.js), and with
// the option damageAt = 'edges' (nodal.js).
//
// Only nodes with ice take part. They are numbered 0, 1, … in the order of the model, along
// a space-filling curve (mesh/order.js), and the edges in the order of their first cell. So a range
// of them is a compact patch of the map. Each thread has a range of the nodes, with their cells, and one
// of the edges. It reads what is next to its patch too, but writes only its own. The results do not
// depend on the number of threads at all (see numerics/edges.js).
//
// The rheology gets views of the arrays, for the range of the thread, as in the element scheme. The
// edges come in short pieces: what is computed for them on the way then stays in the processor's cache.
//
// job: plain data, shared between threads (in shared memory) when K > 1
//   K                    number of threads
//   op                   the edges (numerics/edges.js)
//   us, vs               velocities of the nodes; a last one, 0, stands for all nodes on the coast
//   u, v                 sums of the velocities of the sub-steps so far, without the last one; zero at the start
//   mass, rarea, cor, fixed          per node, see physics/momentum.js
//   c, h, area, size     per cell, for the rheology
//   state                the memory of the rheology that belongs to the edges
//   sxx, syy, sxy        stress of the edges
//   damage               the memory of the rheology that belongs to the cells; null if there is none
//   ice, keep, held      per cell: see `ice` in rheology/_template.js, and the two numbers of above
//   params, forcing, dx, res, dt (full step), nsub (number of sub-steps), rheologyId
//   given                true if the velocities are given and stay as they are (for tests)
//   ctl                  K > 1: barrier (substep.js)

import { edgeStrainRate, edgeMean, cellStress, nodeForce } from '../numerics/edges.js';
import { solveVelocity } from '../physics/momentum.js';
import { barrier } from './substep.js';

const PIECE = 512;                                    // edges

// f(array, name) for each of the arrays in an object, by the same names
export const each = (arrays, f) => Object.fromEntries(Object.entries(arrays).map(([name, a]) => [name, f(a, name)]));

// Run all sub-steps for thread `id`. rh: the rheology; work: this thread's scratch memory
// for rh.prepare (kept between steps).
export function runSubsteps(job, id, rh, work) {
  const { K, op, us, vs, u, v, sxx, syy, sxy, damage, ice, keep, held, forcing, nsub } = job;
  const m = u.length, n = op.volume.length, dt = job.dt / nsub, wait = () => { if (K > 1) barrier(job.ctl, K); };
  const from = Math.floor(m * id / K), to = Math.floor(m * (id + 1) / K), mine = a => a.subarray(from, to);
  const first = Math.floor(n * id / K), last = Math.floor(n * (id + 1) / K);
  const F = n => new Float64Array(n), all = { dt: job.dt, dx: job.dx, res: job.res, p: job.params };

  // my cells, with the mean stress of their edges
  const mean = [F(m), F(m), F(m)], cells = damage && {
    ...all, ne: to - from, work, c: mine(job.c), h: mine(job.h), area: mine(job.area), size: mine(job.size),
    state: each(damage, mine), ice: each(ice, mine), keep: mine(keep), held: mine(held),
    sxx: mine(mean[0]), syy: mine(mean[1]), sxy: mine(mean[2]),
  };
  if (cells) {
    if (rh.prepare) rh.prepare(cells);                // terms that stay fixed during the sub-steps
    cells.dt = dt;
    wait();                                           // the edges need the ice of cells of other threads
  }

  // my edges, in pieces: the ones from ≤ e < to. The ice at an edge is the mean of its two cells
  const pieces = [], strain = { exx: F(PIECE), eyy: F(PIECE), exy: F(PIECE) };
  const changing = Object.keys(ice ?? {}).filter(name => rh.ice[name]);
  const between = Object.fromEntries(changing.map(name => [name, F(PIECE)]));
  for (let a = first; a < last; a += PIECE) {
    const b = Math.min(a + PIECE, last), part = q => q.subarray(a, b), short = q => q.subarray(0, b - a);
    const atEdges = q => edgeMean(op, q, F(b - a), a, b);
    const ctx = { ...all, ne: b - a, state: each(job.state, part), ...each(strain, short) };
    if (cells) ctx.ice = each(ice, (q, name) => (between[name] ? short(between[name]) : atEdges(q)));
    else {
      Object.assign(ctx, { c: atEdges(job.c), h: atEdges(job.h), area: atEdges(job.area), size: atEdges(job.size) });
      Object.assign(ctx, { sxx: part(sxx), syy: part(syy), sxy: part(sxy) });
      ctx.work = (work.pieces ??= [])[pieces.length] ??= {};
      if (rh.prepare) rh.prepare(ctx);
    }
    ctx.dt = dt;
    pieces.push({ a, b, ctx });
  }

  const fx = F(m), fy = F(m), nodes = {
    u: mine(us), v: mine(vs), mass: mine(job.mass), rarea: mine(job.rarea), cor: mine(job.cor), fixed: mine(job.fixed),
    fx: mine(fx), fy: mine(fy), newDrag: nsub === 1,
  };

  for (let k = 0; k < nsub; k++) {
    if (k > 0) for (let i = from; i < to; i++) { u[i] += us[i]; v[i] += vs[i]; }
    for (const { a, b, ctx } of pieces) {
      edgeStrainRate(op, us, vs, ctx.exx, ctx.eyy, ctx.exy, a, b);
      if (cells) {
        for (const name of changing) edgeMean(op, ice[name], between[name], a, b);
        rh.edgeStress(ctx);
      } else rh.stress(ctx);
    }
    wait();
    if (cells) {
      cellStress(op, sxx, syy, sxy, ...mean, from, to);
      rh.cellDamage(cells);
      wait();
      relieve(op, keep, held, sxx, syy, sxy, first, last);
      wait();
    }
    nodeForce(op, sxx, syy, sxy, fx, fy, from, to);
    if (!job.given) solveVelocity(nodes, forcing, dt);
    wait();
  }
}

// What is left of the stress of the edges from ≤ e < to when the damage of their cells has grown
export function relieve({ pair }, keep, held, sxx, syy, sxy, from, to) {
  for (let e = from; e < to; e++) {
    const i = pair[2 * e], j = pair[2 * e + 1], f = 0.5 * (keep[i] + keep[j]);
    if (f === 1) continue;                            // all of it, as in most places
    const back = 0.5 * (held[i] + held[j]);
    sxx[e] = f * sxx[e] + back; syy[e] = f * syy[e] + back; sxy[e] *= f;
  }
}
