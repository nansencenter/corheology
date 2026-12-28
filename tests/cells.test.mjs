// Strain rate on the nodes, for the nodal scheme (src/numerics/cells.js).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { generateMesh, OPEN } from '../src/mesh/generate.js';
import { createOutline } from '../src/mesh/outline.js';
import { triangulate } from '../src/mesh/voronoi.js';
import { geometry } from '../src/numerics/fem.js';
import { cellWeights, cellStrainRate } from '../src/numerics/cells.js';

// a square, open on the right, with a cape on the left: the triangulation has triangles on land there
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
  const F = n => new Float64Array(n), n = x.length, ne = mesh.tri.length / 3;
  const g = { area: F(ne), nx: F(3 * ne), ny: F(3 * ne) }, t = { exx: F(ne), eyy: F(ne), exy: F(ne) };
  const u = F(n), v = F(n), out = [F(n), F(n), F(n)];
  for (let i = 0; i < n; i++) [u[i], v[i]] = flow(x[i], y[i], i);
  geometry(x, y, mesh.tri, g);
  cellStrainRate(u, v, mesh.tri, cellWeights(mesh, no, water), g, t, ...out);
  return i => out.map(e => e[i]);
}

test('linear flow: the strain rate is exact in every cell; a rotation gives zero', () => {
  const s = nodes(20e3), n = s.x.length;
  assert.ok(s.mesh.share.filter(w => w < 0).length > 100, 'obtuse triangles, with negative shares, are part of the test');
  assert.ok(s.mesh.keep.filter(k => !k).length > 10, 'and so are triangles on land');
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

test('ice edge: the velocity of the open water makes no difference, but the coast is a wall', t => {
  const s = nodes(20e3), { x, y, no, type, mesh: { tri, nb } } = s, n = x.length, rand = random(3);
  // ice on the left, up to a wavy edge; a hole in it, as wide as one node; the open boundary is water too
  const hole = x.findIndex((X, i) => i >= no && Math.hypot(X - 0.2 * L, y[i] - 0.8 * L) < 20e3);
  const water = Uint8Array.from(x, (X, i) => (i < no ? type[i] === OPEN : i === hole || X > 0.6 * L + 60e3 * Math.sin(y[i] / 50e3)));
  const wet = new Uint8Array(n), dry = new Uint8Array(n); // nodes with a triangle that touches open water, or with one that does not
  for (let q = 0; q < tri.length; q += 3) {
    const corners = tri.subarray(q, q + 3), kind = corners.some(i => water[i]) ? wet : dry;
    for (const i of corners) kind[i] = 1;
  }
  const any = Array.from({ length: n }, () => [rand(), rand()]);   // any velocity, m/s

  const linear = strain(s, (X, Y, i) => (water[i] ? any[i] : [0.1 + 3e-7 * X - 9e-7 * Y, -0.2 + 2e-7 * X - 1e-6 * Y]), water);
  const weight = cellWeights(s.mesh, no, water), sum = new Float64Array(n);
  tri.forEach((i, q) => {
    sum[i] += weight[q];
    if (wet[i]) assert.ok(weight[q] >= 0, `node ${i} at the ice edge: a true mean has no negative weights, ${weight[q]}`);
  });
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
    if (!atCoast) assert.ok(e(i).every(v => Math.abs(v) < 1e-18), `node ${i}, away from the coast, does not deform: ${e(i)}`);
    else if (!wet[i]) { coast++; assert.ok(Math.hypot(...e(i)) > 1e-7, `node ${i} at the coast deforms: ${e(i)}`); }
  }
  assert.ok(coast > 40, `${coast} cells at the coast`);
});
