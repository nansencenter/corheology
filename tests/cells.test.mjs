// Strain rate, force and damping on the nodes, for the nodal scheme (src/numerics/cells.js).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { generateMesh, OPEN } from '../src/mesh/generate.js';
import { createOutline } from '../src/mesh/outline.js';
import { triangulate } from '../src/mesh/voronoi.js';
import { cellWeights, cellOperator, cellStrainRate, cellForce, cellSizes, actingCells, which } from '../src/numerics/cells.js';

// a square, open on the right, with a cape on the left
const L = 800e3, domain = { rings: [{
  pts: [[0, 0], [L, 0], [L, L], [0, L], [0, 0.6 * L], [0.4 * L, 0.5 * L], [0, 0.4 * L]],
  type: ['closed', 'open', 'closed', 'closed', 'closed', 'closed', 'closed'], sharp: true,
}] };
function random(seed) {                                    // repeatable, −1..1
  let s = seed;
  return () => { s = (s * 16807) % 2147483647; return 2 * s / 2147483647 - 1; };
}
// nodes with the spacing h; the interior ones moved about, as after a long drift
function nodes(h) {
  const mesh = generateMesh(domain, { h }), outline = createOutline(mesh, h), rand = random(1);
  const x = Float64Array.from(outline.order, i => mesh.x[i]), y = Float64Array.from(outline.order, i => mesh.y[i]);
  for (let round = 0; round < 4; round++) for (let i = outline.no; i < x.length; i++) {
    const X = x[i] + 0.25 * h * rand(), Y = y[i] + 0.25 * h * rand();
    if (!outline.meets(x[i], y[i], X, Y)) { x[i] = X; y[i] = Y; }
  }
  return { x, y, no: outline.no, type: outline.type, mesh: triangulate(x, y, outline) };
}
// strain rate [ε̇11, ε̇22, ε̇12] of every node, if the velocity is flow(x, y, node) -> [u, v]
function strain({ x, y, no, mesh }, flow, water = new Uint8Array(x.length)) {
  const n = x.length, F = () => new Float64Array(n), u = F(), v = F(), out = [F(), F(), F()];
  for (let i = 0; i < n; i++) [u[i], v[i]] = flow(x[i], y[i], i);
  cellStrainRate(cellOperator(x, y, mesh, no, water, F()), u, v, ...out);
  return i => out.map(e => e[i]);
}

test('linear flow: the strain rate is exact in every cell; a rotation gives zero', () => {
  const s = nodes(20e3), n = s.x.length;
  assert.ok(s.mesh.share.filter(w => w < 0).length > 100, 'obtuse triangles, with negative shares, are part of the test');
  // velocity gradients ∂u/∂x, ∂u/∂y, ∂v/∂x, ∂v/∂y, 1/s
  for (const [name, [ux, uy, vx, vy]] of [['opening', [1e-6, 0, 0, 1e-6]], ['shear', [0, 1e-6, 0, 0]],
    ['both, with rotation', [3e-7, -9e-7, 2e-7, -1e-6]], ['rotation', [0, -1e-6, 1e-6, 0]]]) {
    const e = strain(s, (x, y) => [0.1 + ux * x + uy * y, -0.2 + vx * x + vy * y]), exact = [ux, vy, (uy + vx) / 2];
    for (let i = 0; i < n; i++) {
      const want = i < s.no ? [0, 0, 0] : exact;           // no strain rate on the outline
      e(i).forEach((v, k) => assert.ok(Math.abs(v - want[k]) < 1e-18, `${name}, node ${i}: ${v}, ${want[k]} expected`));
    }
  }
});

test('a cell counts each triangle around it by the part that lies in the cell', () => {
  const { x, no, mesh } = nodes(20e3), { tri, share } = mesh, { weight, size } = cellWeights(mesh, no, new Uint8Array(x.length));
  let seen = 0;
  for (let q = 0; q < tri.length; q++) {
    const t = q - q % 3, parts = share.subarray(t, t + 3), area = parts[0] + parts[1] + parts[2];
    // not next to the outline, where cells reach up to the coast, nor in obtuse triangles, where small parts are made larger
    if (Math.min(...parts) < 0.05 * area || Math.min(...tri.subarray(t, t + 3)) < no) continue;
    assert.ok(Math.abs(weight[q] * size[tri[q]] - share[q]) < 1e-9 * area, `corner ${q}: ${weight[q] * size[tri[q]]}, ${share[q]} expected`);
    seen++;
  }
  assert.ok(seen > 3000, `${seen} corners`);
});

test('smooth flow: the error halves with the mesh spacing', t => {
  const U = 0.2, k = 2 * Math.PI / 400e3;                  // waves, 400 km long
  const flow = (x, y) => [U * Math.sin(k * x) * Math.cos(k * y), U * Math.cos(k * x + k * y / 2)];
  const exact = (x, y) => {
    const s = Math.sin(k * x + k * y / 2);
    return [U * k * Math.cos(k * x) * Math.cos(k * y), -U * k * s / 2, -U * k * (Math.sin(k * x) * Math.sin(k * y) + s) / 2];
  };
  const error = [40e3, 20e3, 10e3].map(h => {              // root mean square, relative to the strain rate
    const s = nodes(h), e = strain(s, flow);
    let off = 0, all = 0;
    for (let i = s.no; i < s.x.length; i++) {
      const want = exact(s.x[i], s.y[i]), size = ([xx, yy, xy]) => s.mesh.area[i] * (xx * xx + yy * yy + 2 * xy * xy);
      off += size(e(i).map((v, q) => v - want[q])); all += size(want);
    }
    return Math.sqrt(off / all);
  });
  t.diagnostic(`error ${error.map(e => (100 * e).toFixed(1) + ' %').join(', ')} at 40, 20 and 10 km`);
  assert.ok(error[2] < 0.06, `${error[2]} at 10 km`);
  for (const f of [error[0] / error[1], error[1] / error[2]]) assert.ok(f > 1.8 && f < 2.6, `falls by the factor ${f}`);
});

// ice on the left, up to a wavy edge; a hole in it, as wide as one node; the open boundary is water too
function openWater({ x, y, no, type }) {
  const hole = x.findIndex((X, i) => i >= no && Math.hypot(X - 0.2 * L, y[i] - 0.8 * L) < 20e3);
  return Uint8Array.from(x, (X, i) => (i < no ? type[i] === OPEN : i === hole || X > 0.6 * L + 60e3 * Math.sin(y[i] / 50e3)));
}

test('ice edge: the velocity of the open water makes no difference, but the coast is a wall', t => {
  const s = nodes(20e3), { x, y, no, mesh: { tri, nb } } = s, n = x.length, rand = random(3), water = openWater(s);
  const wet = new Uint8Array(n), dry = new Uint8Array(n); // nodes with a triangle that touches open water, or with one that does not
  for (let q = 0; q < tri.length; q += 3) {
    const corners = tri.subarray(q, q + 3), kind = corners.some(i => water[i]) ? wet : dry;
    for (const i of corners) kind[i] = 1;
  }
  const any = Array.from({ length: n }, () => [rand(), rand()]);   // any velocity, m/s

  const linear = strain(s, (X, Y, i) => (water[i] ? any[i] : [0.1 + 3e-7 * X - 9e-7 * Y, -0.2 + 2e-7 * X - 1e-6 * Y]), water);
  const { weight, size } = cellWeights(s.mesh, no, water), whole = cellWeights(s.mesh, no, new Uint8Array(n)).size, sum = new Float64Array(n);
  tri.forEach((i, q) => { sum[i] += weight[q]; });
  let edge = 0;
  for (let i = 0; i < n; i++) {
    const some = i >= no && !water[i] && dry[i];
    assert.ok(Math.abs(sum[i] - (some ? 1 : 0)) < 1e-12, `node ${i}: weights add up to ${sum[i]}`);
    const want = some ? [3e-7, -1e-6, -3.5e-7] : [0, 0, 0];
    linear(i).forEach((v, k) => assert.ok(Math.abs(v - want[k]) < 1e-18, `node ${i} at ${x[i]}, ${y[i]}: ${v}, ${want[k]} expected`));
    if (some && wet[i]) edge++;
  }
  t.diagnostic(`${edge} cells at the ice edge`);
  assert.ok(edge > 40);

  // Ice that moves as one piece along a coast at rest deforms there, but not at its edge
  const moves = (X, Y, i) => (i < no ? [0, 0] : [0.1, 0.05]), e = strain(s, moves, water), all = strain(s, moves);
  let coast = 0;
  for (let i = no; i < n; i++) {
    if (water[i]) continue;
    if (!wet[i]) e(i).forEach((v, k) => assert.ok(Math.abs(v - all(i)[k]) < 1e-18, `node ${i}, away from open water, does not change`));
    const atCoast = nb.list.subarray(nb.start[i], nb.start[i + 1]).some(j => j < no && !water[j]);
    if (!atCoast) {
      assert.ok(e(i).every(v => Math.abs(v) < 1e-18), `node ${i}, away from the coast, does not deform: ${e(i)}`);
      assert.ok(Math.abs(size[i] / whole[i] - 1) < 1e-12, `node ${i} acts with all its ice, although triangles are left out: ${size[i]}, ${whole[i]} m²`);
    } else if (!wet[i]) { coast++; assert.ok(Math.hypot(...e(i)) > 1e-7, `node ${i} at the coast deforms: ${e(i)}`); }
  }
  assert.ok(coast > 40, `${coast} cells at the coast`);
  // with the strip along the coast, the cells cover all triangles that have a node with ice
  const domain = tri.reduce((A, i, q) => (tri.subarray(q - q % 3, q - q % 3 + 3).some(j => j >= no) ? A + s.mesh.share[q] : A), 0);
  assert.ok(Math.abs(whole.reduce((A, v) => A + v, 0) / domain - 1) < 1e-12, 'the cells cover the domain');
});

test('force: for any motion, its power is that of the stress in the cells', () => {
  const s = nodes(20e3), { x, y, no, mesh } = s, n = x.length, rand = random(5), F = f => Float64Array.from({ length: n }, (_, i) => (i < no ? 0 : f()));
  const still = [F(() => 0), F(() => 0), new Float64Array(4 * n)];   // nothing for the damping
  for (const water of [new Uint8Array(n), openWater(s)]) {
    const h = F(() => 2 + rand()), u = F(rand), v = F(rand), S = [0, 1, 2].map(() => F(() => 1e4 * rand()));
    const op = cellOperator(x, y, mesh, no, water, h), { size } = cellWeights(mesh, no, water), e = [0, 1, 2].map(() => F(() => NaN)), f = [0, 1].map(() => F(() => 0));
    cellStrainRate(op, u, v, ...e);
    cellForce(op, ...S, ...still, ...f);
    let force = 0, stress = 0, all = 0;
    for (let i = no; i < n; i++) {
      const p = u[i] * f[0][i] + v[i] * f[1][i];
      force += p; all += Math.abs(p);
      stress += size[i] * h[i] * (S[0][i] * e[0][i] + S[1][i] * e[1][i] + 2 * S[2][i] * e[2][i]);
      if (water[i]) assert.ok(p === 0 && e.every(k => k[i] === 0), `node ${i} in open water`);
    }
    assert.ok(all > 0 && Math.abs(force + stress) < 1e-12 * all, `power ${force} W of the force, ${stress} W of the stress`);
  }
});

test('uniform stress in compact ice gives no force, not even next to a coast', () => {
  const { x, y, no, type, mesh } = nodes(20e3), n = x.length, F = v => new Float64Array(n).fill(v), f = [F(0), F(0)];
  cellForce(cellOperator(x, y, mesh, no, Uint8Array.from(x, (_, i) => i < no && type[i] === OPEN), F(2)),
    F(-3e4), F(-1e4), F(5e3), F(0), F(0), new Float64Array(4 * n), ...f);
  const force = i => Math.hypot(f[0][i], f[1][i]) / (2 * 3e4 * 20e3);   // relative to the load on one cell
  let coast = 0;
  for (let i = no; i < n; i++) {
    const near = [...mesh.nb.list.subarray(mesh.nb.start[i], mesh.nb.start[i + 1])];
    if (near.some(j => type[j] === OPEN || [...mesh.nb.list.subarray(mesh.nb.start[j], mesh.nb.start[j + 1])].some(k => type[k] === OPEN))) continue;
    assert.ok(force(i) < 1e-12, `node ${i}: ${force(i)}`);
    if (near.some(j => j < no)) coast++;
  }
  assert.ok(coast > 40, `${coast} cells at the coast`);
});

// Force of the damping alone, N, for the displacements dx, dy of the nodes, m (0 on the outline)
function damping(op, dx, dy) {
  const n = dx.length, F = () => new Float64Array(n), sum = new Float64Array(4 * n), fx = F(), fy = F();
  cellStrainRate(op, dx, dy, F(), F(), F(), sum);
  cellForce(op, F(), F(), F(), dx, dy, sum, fx, fy);
  return [fx, fy];
}

test('damping: a stress α E (∇D_t − ∇D_i) in each triangle; it takes up energy and never gives any', () => {
  const s = nodes(20e3), { x, y, no, mesh, mesh: { tri } } = s, n = x.length, rand = random(7), F = f => Float64Array.from({ length: n }, f);
  // gradient ∂a/∂x, ∂a/∂y, ∂b/∂x, ∂b/∂y in the triangle with the corners tri[q] to tri[q + 2]
  const gradient = ([a, b], q) => {
    const [i, j, k] = tri.subarray(q, q + 3), A = (x[j] - x[i]) * (y[k] - y[i]) - (x[k] - x[i]) * (y[j] - y[i]);
    return [a, b].flatMap(f => [((f[j] - f[i]) * (y[k] - y[i]) - (f[k] - f[i]) * (y[j] - y[i])) / A, ((x[j] - x[i]) * (f[k] - f[i]) - (x[k] - x[i]) * (f[j] - f[i])) / A]);
  };
  // the same, in triangle and cell, less the mean over the cell
  const other = (motion, weight) => {
    const g = Array.from({ length: tri.length / 3 }, (_, t) => gradient(motion, 3 * t)), mean = Array.from({ length: n }, () => [0, 0, 0, 0]);
    tri.forEach((i, q) => g[Math.floor(q / 3)].forEach((v, k) => { mean[i][k] += weight[q] * v; }));
    return q => g[Math.floor(q / 3)].map((v, k) => v - mean[tri[q]][k]);
  };
  for (const water of [new Uint8Array(n), openWater(s)]) {
    const h = F(() => 2 + rand()), stiff = F(() => 10 ** (6 + 2 * rand()));   // thickness 1–3 m, α E from 10⁴ to 10⁸ Pa
    const D = [0, 1].map(() => F((_, i) => (i < no ? 0 : rand()))), W = [F(rand), F(rand)];   // displacement, and any other motion, also of the outline
    const { weight, size } = cellWeights(mesh, no, water), f = damping(cellOperator(x, y, mesh, no, water, h, stiff), ...D);
    const d = other(D, weight), w = other(W, weight);
    let force = 0, stress = 0, all = 0, energy = 0;
    for (let i = 0; i < n; i++) { const p = W[0][i] * f[0][i] + W[1][i] * f[1][i]; force += p; all += Math.abs(p); }
    tri.forEach((i, q) => {
      assert.ok(weight[q] >= 0, `node ${i}: weight ${weight[q]}; with a negative one the damping would push`);
      if (weight[q] === 0) return;
      const V = stiff[i] * size[i] * h[i] * weight[q], a = d(q), b = w(q);
      stress += V * a.reduce((p, v, k) => p + v * b[k], 0); energy += V * a.reduce((p, v) => p + v * v, 0);
    });
    assert.ok(Math.abs(force + stress) < 1e-11 * all, `${force} J of the force, ${stress} J of the stress, for any motion`);
    const own = D[0].reduce((p, v, i) => p + v * f[0][i] + D[1][i] * f[1][i], 0);
    assert.ok(energy > 0 && Math.abs(own / energy + 1) < 1e-11, `${own} J against its own displacement, ${energy} J expected`);
    // the ice pushes only against itself and the coast
    const total = [f[0], f[1], F((_, i) => x[i] * f[1][i] - y[i] * f[0][i])].map(a => Math.abs(a.reduce((p, v) => p + v, 0)) / a.reduce((p, v) => p + Math.abs(v), 0));
    assert.ok(total.every(r => r < 1e-11), `forces along x and y, and torques, that are left: ${total}`);
  }
});

test('damping: no force where the ice deforms evenly; a node that is out of place is pulled back', () => {
  const s = nodes(20e3), { x, y, no, mesh } = s, n = x.length, F = f => Float64Array.from({ length: n }, f), one = F(() => 1), water = openWater(s);
  const size = ([a, b], some = () => true) => Math.max(...a.map((v, i) => (some(i) ? Math.hypot(v, b[i]) : 0))), op = cellOperator(x, y, mesh, no, water, one, F(() => 1e8));
  const near = i => [...mesh.nb.list.subarray(mesh.nb.start[i], mesh.nb.start[i + 1])], inner = i => i >= no && near(i).every(j => j >= no && near(j).every(k => k >= no));
  const D = f => F((_, i) => (i < no ? 0 : f(x[i], y[i])));   // the outline is at rest, so the cells next to it deform
  const even = damping(op, D((X, Y) => 0.1 + 3e-6 * X - 9e-6 * Y), D((X, Y) => -0.2 + 2e-6 * X - 1e-5 * Y));
  // one node out of place by 0.2 m, about as much as neighbours move relative to each other above
  const i0 = x.findIndex((X, i) => i >= no && Math.hypot(X - 0.3 * L, y[i] - 0.2 * L) < 20e3), bump = [F((_, i) => (i === i0 ? 0.2 : 0)), F(() => 0)];
  const f = damping(op, ...bump);
  assert.ok(size(even, inner) < 1e-9 * size(f), `${size(even, inner)} N in even deformation, ${size(f)} N with one node out of place`);
  assert.ok(f[0][i0] < 0 && Math.abs(f[1][i0]) < 0.5 * -f[0][i0], `it pulls the node back: ${f[0][i0]}, ${f[1][i0]} N`);
  // without a stiffness there is none
  assert.equal(size(damping(cellOperator(x, y, mesh, no, water, one), ...bump)), 0);
});

test('for the nodes with ice alone, and for a part of them: the same to the last bit', () => {
  const s = nodes(20e3), { x, y, no, mesh } = s, n = x.length, rand = random(9), water = openWater(s), ice = i => i >= no && !water[i];
  const cells = which(n, ice), m = cells.length, pick = a => Float64Array.from(cells, i => a[i]);
  assert.ok([...cells].every(ice) && m === Array.from(x, (_, i) => ice(i)).filter(q => q).length && m < 0.8 * n, `${m} of ${n} nodes`);
  // coast and water are at rest
  const F = f => Float64Array.from({ length: n }, (_, i) => (ice(i) ? f() : 0)), h = F(() => 2 + rand()), stiff = F(() => 1e7 * (2 + rand()));
  const [u, v, dx, dy, ...S] = Array.from({ length: 7 }, (_, k) => F(() => (k < 4 ? 1 : 1e4) * rand()));
  const op = cellOperator(x, y, mesh, no, water, h, stiff), own = cellOperator(x, y, mesh, no, water, pick(h), pick(stiff), cells);
  const run = (op, pick, acting) => {
    const N = pick(u).length, [exx, eyy, exy, fx, fy] = Array.from({ length: 5 }, () => new Float64Array(N)), sum = new Float64Array(4 * N);
    cellStrainRate(op, pick(u), pick(v), exx, eyy, exy, sum);
    cellForce(op, ...S.map(pick), pick(dx), pick(dy), sum, fx, fy, acting);
    return { exx, eyy, exy, fx, fy };
  };
  const all = run(op, a => a), some = run(own, pick);
  for (const [k, a] of Object.entries(all)) assert.ok(cells.every((i, c) => some[k][c] === a[i]) && some[k].some(q => q !== 0), k);
  // each thread adds up the forces on a range of the nodes, from the cells that act on them
  for (const K of [2, 5]) for (let k = 0; k < K; k++) {
    const from = Math.floor(m * k / K), to = Math.floor(m * (k + 1) / K), acting = actingCells(own, from, to), part = run(own, pick, acting);
    assert.ok(acting.length >= to - from && acting.length < to - from + 0.4 * m / K && acting.every((c, q) => q === 0 || c > acting[q - 1]), `${acting.length} cells act on ${to - from} nodes`);
    for (const f of ['fx', 'fy']) assert.ok(part[f].subarray(from, to).every((q, i) => q === some[f][from + i]), `${f} of part ${k + 1} of ${K}`);
    // the strain rate of these cells, and no others
    const e = Array.from({ length: 3 }, () => new Float64Array(m).fill(NaN));
    cellStrainRate(own, pick(u), pick(v), ...e, null, from, to);
    assert.ok(e[0].every((q, i) => (i >= from && i < to ? q === some.exx[i] : Number.isNaN(q))), `strain rate of part ${k + 1} of ${K}`);
  }
});

test('sizes of a cell: mean distance to its neighbours, smallest altitude of its triangles', () => {
  const { x, y, mesh } = nodes(50e3), { size, alt } = cellSizes(x, y, mesh), { tri } = mesh;
  const around = Array.from(x, () => ({ far: new Map(), low: Infinity }));
  const far = (i, j) => Math.hypot(x[i] - x[j], y[i] - y[j]);
  for (let q = 0; q < tri.length; q += 3) {
    const t = [...tri.subarray(q, q + 3)], [a, b, c] = [far(t[1], t[2]), far(t[2], t[0]), far(t[0], t[1])];
    const s = (a + b + c) / 2, height = 2 * Math.sqrt(s * (s - a) * (s - b) * (s - c)) / Math.max(a, b, c);   // Heron
    for (const i of t) {
      around[i].low = Math.min(around[i].low, height);
      for (const j of t) if (j !== i) around[i].far.set(j, far(i, j));
    }
  }
  around.forEach(({ far, low }, i) => {
    const mean = [...far.values()].reduce((p, d) => p + d, 0) / far.size;
    assert.ok(Math.abs(size[i] / mean - 1) < 1e-9 && Math.abs(alt[i] / low - 1) < 1e-9, `node ${i}: ${size[i]}, ${mean}; ${alt[i]}, ${low}`);
  });
});
