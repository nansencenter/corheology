// Strain rate, stress and force at the edges between cells, for the nodal scheme (src/numerics/edges.js).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { generateMesh, OPEN } from '../src/mesh/generate.js';
import { createOutline } from '../src/mesh/outline.js';
import { triangulate } from '../src/mesh/voronoi.js';
import { edgeOperator, edgeStrainRate, nodeForce, cellMean, cellStress, edgeMean, edgeAt, evenOutStress, cellSizes, which } from '../src/numerics/edges.js';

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
const zeros = n => new Float64Array(n), dry = s => new Uint8Array(s.x.length);
const three = n => [zeros(n), zeros(n), zeros(n)];
// strain rate [ε̇11, ε̇22, ε̇12] of the edges, and its mean in the cells, if the velocity is flow(x, y, node) -> [u, v]
function strain(s, flow, water = dry(s)) {
  const { x, y, no, mesh } = s, u = zeros(x.length), v = zeros(x.length), op = edgeOperator(x, y, mesh, no, water, zeros(x.length).fill(1));
  for (let i = 0; i < x.length; i++) [u[i], v[i]] = flow(x[i], y[i], i);
  const edges = three(op.volume.length), cells = three(x.length);
  edgeStrainRate(op, u, v, ...edges);
  edges.forEach((e, k) => cellMean(op, e, cells[k]));
  return { op, edge: i => edges.map(e => e[i]), cell: i => cells.map(e => e[i]) };
}
const area = ({ x, y }, a, b, c) => ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2;

test('linear flow: the strain rate is exact at every edge and in every cell; a rotation gives zero', () => {
  const s = nodes(20e3), n = s.x.length;
  assert.ok(s.mesh.share.filter(w => w < 0).length > 100, 'obtuse triangles are part of the test');
  // velocity gradients ∂u/∂x, ∂u/∂y, ∂v/∂x, ∂v/∂y, 1/s
  for (const [name, [ux, uy, vx, vy]] of [['opening', [1e-6, 0, 0, 1e-6]], ['shear', [0, 1e-6, 0, 0]],
    ['both, with rotation', [3e-7, -9e-7, 2e-7, -1e-6]], ['rotation', [0, -1e-6, 1e-6, 0]]]) {
    const e = strain(s, (x, y) => [0.1 + ux * x + uy * y, -0.2 + vx * x + vy * y]), exact = [ux, vy, (uy + vx) / 2];
    const good = (got, want, what) => got.forEach((v, k) => assert.ok(Math.abs(v - want[k]) < 1e-18, `${name}, ${what}: ${v}, ${want[k]} expected`));
    for (let k = 0; k < e.op.volume.length; k++) good(e.edge(k), exact, `edge ${k}`);
    for (let i = 0; i < n; i++) good(e.cell(i), i < s.no ? [0, 0, 0] : exact, `cell ${i}`);   // none on the outline
  }
});

test('an edge has a third of each of its triangles, with the ice of its two cells; nodes on the coast hold none', () => {
  const s = nodes(20e3), { x, y, no, mesh: { tri, twin, nb } } = s, n = x.length, rand = random(2), h = zeros(n).map((_, i) => (i < no ? NaN : 2 + rand()));
  const op = edgeOperator(x, y, s.mesh, no, dry(s), h), seen = new Map(), sum = zeros(n);
  for (let k = 0; k < op.volume.length; k++) {
    const [a, b] = op.ends.subarray(2 * k, 2 * k + 2), [i, j] = op.pair.subarray(2 * k, 2 * k + 2);
    assert.ok(i >= no && j >= no, 'cells of nodes on the coast hold no ice');
    if (a >= no && b >= no) assert.deepEqual([i, j].sort(), [a, b].sort());
    else if (a >= no || b >= no) assert.ok(i === j && i === Math.max(a, b), `edge ${k} at the coast belongs to the other node`);
    assert.ok(k === 0 || Math.min(i, j) >= Math.min(...op.pair.subarray(2 * k - 2, 2 * k)), 'in the order of the first cell');
    seen.set(Math.min(a, b) * n + Math.max(a, b), [k, op.volume[k] / ((h[i] + h[j]) / 2)]);
    sum[i] += op.volume[k] / 2; sum[j] += op.volume[k] / 2;
  }
  let left = 0;
  for (let q = 0; q < tri.length; q++) {
    if (twin[q] > q) continue;                             // each edge once
    const t = q - q % 3, u = twin[q] - twin[q] % 3, a = tri[q], b = tri[q % 3 === 2 ? q - 2 : q + 1];
    const A = area(s, ...tri.subarray(t, t + 3)) + (twin[q] < 0 ? 0 : area(s, ...tri.subarray(u, u + 3)));
    const found = seen.get(Math.min(a, b) * n + Math.max(a, b));
    if (found) assert.ok(Math.abs(found[1] / (A / 3) - 1) < 1e-12, `edge ${a} ${b}: ${found[1]}, ${A / 3} m² expected`);
    else { left++; assert.ok(a < no && b < no, `edge ${a} ${b} is missing`); }
  }
  assert.ok(seen.size === op.volume.length && left < 0.02 * seen.size, `${left} edges between nodes on the coast alone`);
  // the mean over the edges of a cell is weighted by their volume, half of it for an edge of two cells
  const value = zeros(op.volume.length).map(rand), mean = zeros(n), want = zeros(n);
  cellMean(op, value, mean);
  value.forEach((v, k) => { for (const i of op.pair.subarray(2 * k, 2 * k + 2)) want[i] += v * op.volume[k] / 2 / sum[i]; });
  assert.ok(mean.every((v, i) => Math.abs(v - want[i]) < 1e-14) && nb.start.length === n + 1);
});

test('smooth flow: the error falls with the mesh spacing', t => {
  const U = 0.2, k = 2 * Math.PI / 400e3;                  // waves, 400 km long
  const flow = (x, y) => [U * Math.sin(k * x) * Math.cos(k * y), U * Math.cos(k * x + k * y / 2)];
  const exact = (x, y) => {
    const s = Math.sin(k * x + k * y / 2);
    return [U * k * Math.cos(k * x) * Math.cos(k * y), -U * k * s / 2, -U * k * (Math.sin(k * x) * Math.sin(k * y) + s) / 2];
  };
  const error = [40e3, 20e3, 10e3].map(h => {              // root mean square, relative to the strain rate: edges, cells
    const s = nodes(h), { op, edge, cell } = strain(s, flow), size = ([xx, yy, xy]) => xx * xx + yy * yy + 2 * xy * xy;
    const all = [[0, 0], [0, 0]], add = (q, w, got, want) => { all[q][0] += w * size(got.map((v, k) => v - want[k])); all[q][1] += w * size(want); };
    for (let e = 0; e < op.volume.length; e++) { const [a, b] = op.ends.subarray(2 * e, 2 * e + 2); add(0, op.volume[e], edge(e), exact((s.x[a] + s.x[b]) / 2, (s.y[a] + s.y[b]) / 2)); }
    for (let i = s.no; i < s.x.length; i++) add(1, s.mesh.area[i], cell(i), exact(s.x[i], s.y[i]));
    return all.map(([off, all]) => Math.sqrt(off / all));
  });
  t.diagnostic(`error at 40, 20 and 10 km: ${['edges', 'cells'].map((q, k) => `${q} ${error.map(e => (100 * e[k]).toFixed(1) + ' %').join(', ')}`).join('; ')}`);
  for (const k of [0, 1]) {
    assert.ok(error[2][k] < 0.08, `${error[2][k]} at 10 km`);
    for (const f of [error[0][k] / error[1][k], error[1][k] / error[2][k]]) assert.ok(f > 1.7 && f < 2.8, `falls by the factor ${f}`);
  }
});

// equal triangles with sides of the length h: rows of nodes along x, with a coast far away
function rows(h) {
  const N = 40, x = [], y = [], tri = [], at = (i, j) => j * N + i;
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) { x.push((i + (j % 2) / 2) * h); y.push(j * h * Math.sqrt(3) / 2); }
  for (let j = 0; j < N - 1; j++) for (let i = 0; i < N - 1; i++) {
    const [a, b, c, d] = [at(i, j), at(i + 1, j), at(i, j + 1), at(i + 1, j + 1)];
    tri.push(...(j % 2 ? [a, b, d, a, d, c] : [a, b, c, b, d, c]));
  }
  const twin = new Int32Array(tri.length).fill(-1), found = new Map(), next = e => (e % 3 === 2 ? e - 2 : e + 1);
  tri.forEach((a, e) => { const b = tri[next(e)], o = found.get(b * N * N + a); if (o !== undefined) { twin[e] = o; twin[o] = e; } found.set(a * N * N + b, e); });
  return { N, x: Float64Array.from(x), y: Float64Array.from(y), mesh: { tri: Uint32Array.from(tri), twin } };
}

test('zigzag: rows of nodes that move to the right and to the left in turn. The cells feel nothing, the edges do, and push back', () => {
  const h = 10e3, { N, x, y, mesh } = rows(h), n = x.length, one = zeros(n).fill(1), op = edgeOperator(x, y, mesh, 0, new Uint8Array(n), one), m = op.volume.length;
  const inner = i => { const c = i % N, r = Math.floor(i / N); return c > 2 && c < N - 3 && r > 2 && r < N - 3; }, row = i => Math.floor(i / N);
  const u = zeros(n).map((_, i) => (row(i) % 2 ? 0.01 : -0.01)), full = 0.02 / (h * Math.sqrt(3) / 2) / 2;   // ε̇12 of each strip of triangles, 1/s
  const e = three(m), mean = three(n), S = three(m), f = [zeros(n), zeros(n)];
  edgeStrainRate(op, u, zeros(n), ...e);
  e.forEach((a, k) => cellMean(op, a, mean[k]));
  let across = 0, along = 0;
  for (let k = 0; k < m; k++) {
    const [a, b] = op.ends.subarray(2 * k, 2 * k + 2);
    if (!inner(a) || !inner(b)) continue;
    if (row(a) === row(b)) { along++; assert.ok(Math.abs(e[2][k]) < 1e-12 * full, 'between two strips: nothing'); }
    else { across++; assert.ok(Math.abs(Math.abs(e[2][k]) / full - 1) < 1e-12, `in a strip: all of it, ${e[2][k]} of ${full}`); }
  }
  assert.ok(across > 1.9 * along && along > 900, `${across} edges in the strips, ${along} between them`);
  for (let i = 0; i < n; i++) if (inner(i)) assert.ok(mean.every(a => Math.abs(a[i]) < 1e-12 * full), `cell ${i}: ${mean.map(a => a[i])}`);
  // a stress in proportion to the strain rate pushes every node back
  S.forEach((a, k) => a.set(e[k].map(v => 1e10 * v)));
  nodeForce(op, ...S, ...f);
  for (let i = 0; i < n; i++) if (inner(i)) assert.ok(f[0][i] * u[i] < 0 && Math.abs(f[0][i] / f[0][N * 5 + 5]) > 0.999 && Math.abs(f[1][i]) < 1e-9 * Math.abs(f[0][i]), `node ${i}: ${f[0][i]} N`);
});

// ice on the left, up to a wavy edge; a hole in it, as wide as one node; the open boundary is water too
function openWater({ x, y, no, type }) {
  const hole = x.findIndex((X, i) => i >= no && Math.hypot(X - 0.2 * L, y[i] - 0.8 * L) < 20e3);
  return Uint8Array.from(x, (X, i) => (i < no ? type[i] === OPEN : i === hole || X > 0.6 * L + 60e3 * Math.sin(y[i] / 50e3)));
}

test('ice edge: the velocity of the open water makes no difference, but the coast is a wall', t => {
  const s = nodes(20e3), { x, y, no, mesh: { tri, nb } } = s, n = x.length, rand = random(3), water = openWater(s);
  const wet = new Uint8Array(n), some = new Uint8Array(n); // nodes with a triangle that touches open water, or with one that does not
  for (let q = 0; q < tri.length; q += 3) {
    const corners = tri.subarray(q, q + 3), kind = corners.some(i => water[i]) ? wet : some;
    for (const i of corners) kind[i] = 1;
  }
  const any = Array.from({ length: n }, () => [rand(), rand()]);   // any velocity, m/s

  const want = [3e-7, -1e-6, -3.5e-7], good = (got, want) => got.every((v, k) => Math.abs(v - want[k]) < 1e-18);
  const linear = strain(s, (X, Y, i) => (water[i] ? any[i] : [0.1 + 3e-7 * X - 9e-7 * Y, -0.2 + 2e-7 * X - 1e-6 * Y]), water), { op } = linear;
  let edge = 0, single = 0;
  for (let k = 0; k < op.volume.length; k++) {
    const on = op.node.subarray(4 * k, 4 * k + 4);
    assert.ok(good(linear.edge(k), want), `edge ${k}: ${linear.edge(k)}`);
    assert.ok(on.every(i => i < 0 || !water[i]), 'open water is not part of any edge');
    if (on[3] < 0 && op.ends.subarray(2 * k, 2 * k + 2).every(i => i >= no)) single++;
  }
  for (let i = 0; i < n; i++) {
    const is = i >= no && !water[i] && some[i];
    assert.ok(good(linear.cell(i), is ? want : [0, 0, 0]), `node ${i} at ${x[i]}, ${y[i]}: ${linear.cell(i)}`);
    if (is && wet[i]) edge++;
  }
  t.diagnostic(`${edge} cells at the ice edge, ${single} edges with one triangle`);
  assert.ok(edge > 40 && single > 40);

  // Ice that moves as one piece along a coast at rest deforms there, but not at its edge
  const moves = (X, Y, i) => (i < no ? [0, 0] : [0.1, 0.05]), e = strain(s, moves, water), all = strain(s, moves);
  let coast = 0;
  for (let i = no; i < n; i++) {
    if (water[i]) continue;
    const near = nb.list.subarray(nb.start[i], nb.start[i + 1]);
    if (!wet[i] && !near.some(j => wet[j])) e.cell(i).forEach((v, k) => assert.ok(Math.abs(v - all.cell(i)[k]) < 1e-18, `node ${i}, away from open water, does not change`));
    if (!near.some(j => j < no && !water[j])) assert.ok(good(e.cell(i), [0, 0, 0]), `node ${i}, away from the coast, does not deform: ${e.cell(i)}`);
    else if (!wet[i]) { coast++; assert.ok(Math.hypot(...e.cell(i)) > 1e-7, `node ${i} at the coast deforms: ${e.cell(i)}`); }
  }
  assert.ok(coast > 40, `${coast} cells at the coast`);
});

test('force: for any motion, its power is that of the stress; the ice pushes only against itself and the coast', () => {
  const s = nodes(20e3), { x, y, no, mesh } = s, n = x.length, rand = random(5), F = (n, f) => Float64Array.from({ length: n }, (_, i) => f(i));
  for (const water of [dry(s), openWater(s)]) {
    const op = edgeOperator(x, y, mesh, no, water, F(n, i => (i < no ? 0 : 2 + rand()))), m = op.volume.length;
    const u = F(n, rand), v = F(n, rand), S = [0, 1, 2].map(() => F(m, () => 1e4 * rand())), e = three(m), f = [zeros(n), zeros(n)];   // the coast moves too
    edgeStrainRate(op, u, v, ...e);
    nodeForce(op, ...S, ...f);
    const force = F(n, i => u[i] * f[0][i] + v[i] * f[1][i]), stress = F(m, k => op.volume[k] * (S[0][k] * e[0][k] + S[1][k] * e[1][k] + 2 * S[2][k] * e[2][k]));
    const sum = a => a.reduce((p, q) => p + q, 0), size = a => sum(a.map(Math.abs));
    assert.ok(size(force) > 0 && Math.abs(sum(force) + sum(stress)) < 1e-12 * size(force), `power ${sum(force)} W of the force, ${sum(stress)} W of the stress`);
    assert.ok(f.every(a => a.every((q, i) => !water[i] || q === 0)), 'no force in open water');
    for (const a of [...f, F(n, i => x[i] * f[1][i] - y[i] * f[0][i])]) assert.ok(Math.abs(sum(a)) < 1e-11 * size(a), `forces along x and y, and torques, add up to zero: ${sum(a) / size(a)}`);
  }
});

test('uniform stress in compact ice gives no force, not even next to a coast', () => {
  const { x, y, no, type, mesh } = nodes(20e3), n = x.length, op = edgeOperator(x, y, mesh, no, Uint8Array.from(x, (_, i) => i < no && type[i] === OPEN), zeros(n).fill(2));
  const F = v => zeros(op.volume.length).fill(v), f = [zeros(n), zeros(n)];
  nodeForce(op, F(-3e4), F(-1e4), F(5e3), ...f);
  const force = i => Math.hypot(f[0][i], f[1][i]) / (2 * 3e4 * 20e3);   // relative to the load on one cell
  const around = i => [...mesh.nb.list.subarray(mesh.nb.start[i], mesh.nb.start[i + 1])];
  let coast = 0;
  for (let i = no; i < n; i++) {
    if (around(i).some(j => type[j] === OPEN || around(j).some(k => type[k] === OPEN))) continue;
    assert.ok(force(i) < 1e-12, `node ${i}: ${force(i)}`);
    if (around(i).some(j => j < no)) coast++;
  }
  assert.ok(coast > 40, `${coast} cells at the coast`);
});

test('for the nodes with ice alone, and for a part of them: the same to the last bit', () => {
  const s = nodes(20e3), { x, y, no, mesh } = s, n = x.length, rand = random(9), water = openWater(s), ice = i => i >= no && !water[i];
  const cells = which(n, ice), m = cells.length, pick = (a, more = 0) => Float64Array.from({ length: m + more }, (_, k) => (k < m ? a[cells[k]] : 0));
  assert.ok([...cells].every(ice) && m === Array.from(x, (_, i) => ice(i)).filter(q => q).length && m < 0.8 * n, `${m} of ${n} nodes`);
  // coast and water are at rest
  const F = f => Float64Array.from({ length: n }, (_, i) => (ice(i) ? f() : 0)), h = F(() => 2 + rand()), u = F(rand), v = F(rand), q = F(rand);
  const op = edgeOperator(x, y, mesh, no, water, h), own = edgeOperator(x, y, mesh, no, water, pick(h), cells), E = op.volume.length, S = [0, 1, 2].map(() => zeros(E).map(() => 1e4 * rand()));
  // strain rate and mean ice of the edges, mean stress of the cells, force on the nodes; for the edges and nodes from–to of those of the thread
  const run = (op, u, v, q, N, [a, b] = [0, E], [from, to] = [0, N]) => {
    const e = three(b - a), at = zeros(b - a), C = three(N), f = [zeros(N), zeros(N)], one = zeros(N);
    edgeStrainRate(op, u, v, ...e, a, b); edgeMean(op, q, at, a, b); cellStress(op, ...S, ...C, from, to); cellMean(op, S[0], one, from, to); nodeForce(op, ...S, ...f, from, to);
    return { edges: [...e, at], nodes: [...C, one, ...f] };
  };
  assert.deepEqual(own.ends, op.ends);
  const all = run(op, u, v, q, n), some = run(own, pick(u, 1), pick(v, 1), pick(q), m);
  all.edges.forEach((a, k) => assert.ok(a.every((v, e) => v === some.edges[k][e]) && a.some(v => v !== 0), `edges, ${k}`));
  all.nodes.forEach((a, k) => assert.ok(cells.every((i, c) => a[i] === some.nodes[k][c]) && some.nodes[k].some(v => v !== 0), `nodes, ${k}`));
  assert.deepEqual(some.nodes[0], some.nodes[3], 'the mean of one value, and of three at once');
  for (const K of [2, 5]) for (let k = 0; k < K; k++) {
    const range = n => [Math.floor(n * k / K), Math.floor(n * (k + 1) / K)], [a, b] = range(E), [from, to] = range(m);
    const part = run(own, pick(u, 1), pick(v, 1), pick(q), m, [a, b], [from, to]);
    part.edges.forEach((p, j) => assert.deepEqual(p, some.edges[j].slice(a, b), `edges, part ${k + 1} of ${K}`));
    part.nodes.forEach((p, j) => assert.ok(p.every((v, i) => v === (i >= from && i < to ? some.nodes[j][i] : 0)), `nodes, part ${k + 1} of ${K}`));
  }
});

test('an edge is found again by its two nodes, from both sides', () => {
  const { mesh: { nb, tri } } = nodes(50e3), places = new Set();
  for (let q = 0; q < tri.length; q++) {
    const a = tri[q], b = tri[q % 3 === 2 ? q - 2 : q + 1], at = edgeAt(nb, a, b);
    assert.ok(at >= 0 && at === edgeAt(nb, b, a) && nb.list[at] === Math.max(a, b));
    places.add(at);
  }
  assert.equal(places.size, nb.list.length / 2, 'one place for each edge');
  const far = Array.from(nb.start.keys()).find(i => i > 0 && !nb.list.subarray(nb.start[0], nb.start[1]).includes(i));
  for (const [i, j] of [[0, far], [far, 0], [-1, 0], [0, -1], [-1, -1]]) assert.equal(edgeAt(nb, i, j), -1);
});

test('each side of a triangle in the ice has the number of its edge; triangles that touch open water have none', () => {
  const s = nodes(20e3), { x, y, no, mesh } = s, { tri } = mesh, water = openWater(s), op = edgeOperator(x, y, mesh, no, water, zeros(x.length).fill(1));
  const sides = new Uint8Array(op.volume.length);
  let wet = 0, left = 0;
  op.side.forEach((e, q) => {
    const t = q - q % 3, a = tri[q], b = tri[t + (q + 1) % 3];
    if (tri.subarray(t, t + 3).some(i => water[i])) { wet++; assert.equal(e, -1); return; }
    if (e < 0) { left++; assert.ok(a < no && b < no, 'only edges on the coast are left out'); return; }
    sides[e]++;
    assert.deepEqual([...op.ends.subarray(2 * e, 2 * e + 2)].sort(), [a, b].sort());
  });
  assert.ok(op.side.length === tri.length && wet > 1000 && left < 0.02 * tri.length);
  sides.forEach((n, e) => assert.equal(n, op.node[4 * e + 3] < 0 ? 1 : 2, `edge ${e}`));
});

test('evening out the stress of broken ice: a square of two triangles, by hand', () => {
  // sides of 1 m, the diagonal is the edge between nodes 0 and 2. Volumes: 1/3 m³ for the diagonal, 1/6 for each side
  const tri = Uint32Array.of(0, 1, 2, 0, 2, 3), twin = Int32Array.of(-1, -1, 3, 2, -1, -1), op = edgeOperator([0, 1, 1, 0], [0, 0, 1, 1], { tri, twin }, 0, new Uint8Array(4), zeros(4).fill(1));
  const diagonal = Array.from(op.volume).findIndex(v => v > 0.3), all = f => Float64Array.from({ length: 5 }, (_, e) => f(e === diagonal));
  // damage of the diagonal, new stress of the diagonal (6 before) and of the sides (0 before, damage 1); half of the way
  for (const [d, inner, outer] of [[1, 4.5, 0.75], [0.5, 5, 0.5], [0, 6, 0]]) {
    const stress = [all(q => (q ? 6 : 0)), all(q => (q ? -6 : 0))];
    evenOutStress(op, all(q => (q ? d : 1)), stress, 0.5);
    stress.forEach((a, k) => a.forEach((v, e) => assert.ok(Math.abs(v - (k ? -1 : 1) * (e === diagonal ? inner : outer)) < 1e-14, `damage ${d}, edge ${e}: ${v}`)));
  }
});

test('evening out the stress of broken ice: whole ice keeps its stress, no stress is lost, and none leaves the Mohr–Coulomb envelope', () => {
  const s = nodes(20e3), n = s.x.length, rand = random(7), op = edgeOperator(s.x, s.y, s.mesh, s.no, openWater(s), zeros(n).map(() => 2 + rand())), m = op.volume.length;
  const d = zeros(m).map(() => Math.max(0, rand())), S = three(m), room = e => 1 - 0.7 * (S[0][e] + S[1][e]) / 2 - Math.hypot((S[0][e] - S[1][e]) / 2, S[2][e]);
  for (let e = 0; e < m; e++) {                            // anywhere inside, most of it close to the envelope
    const sN = 1.2 - 3 * Math.abs(rand()), tau = (1 - 0.7 * sN) * Math.abs(rand()) ** 0.1, a = Math.PI * rand();
    S[0][e] = sN + tau * Math.cos(a); S[1][e] = sN - tau * Math.cos(a); S[2][e] = tau * Math.sin(a);
  }
  const before = S.map(a => a.slice()), total = a => a.reduce((q, v, e) => q + v * op.volume[e], 0), broken = d.map(q => (q > 0.5 ? 1 : 0));
  // how much the edges of a triangle differ, only between broken ones
  const rough = a => { let sum = 0, k = 0; for (let q = 0; q < op.side.length; q++) { const e = op.side[q], f = op.side[q - q % 3 + (q + 1) % 3]; if (e >= 0 && f >= 0 && broken[e] && broken[f]) { sum += (a[e] - a[f]) ** 2; k++; } } return Math.sqrt(sum / k); };
  for (let k = 0; k < 6; k++) evenOutStress(op, d, S, 0.4);
  S.forEach((a, k) => {
    assert.ok(Math.abs(total(a) - total(before[k])) < 1e-12 * op.volume.reduce((p, v) => p + v), 'the volume mean stays');
    assert.ok(rough(a) < 0.6 * rough(before[k]), `the differences fall from ${rough(before[k])} to ${rough(a)}`);
    a.forEach((v, e) => assert.ok(d[e] > 0 || v === before[k][e], `whole ice at edge ${e}`));
  });
  assert.ok(d.filter(q => q === 0).length > 0.4 * m && d.every((_, e) => room(e) > -1e-12), 'inside the envelope');
  // stress that is the same everywhere stays
  const even = [zeros(m).fill(-3)];
  evenOutStress(op, d, even, 0.9);
  assert.ok(even[0].every(v => Math.abs(v + 3) < 1e-14));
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
