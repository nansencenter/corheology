// Spatial renumbering (mesh/order.js) changes only the numbering, not the mesh.
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh } from '../src/mesh/generate.js';
import { spatialOrder, applyOrder } from '../src/mesh/order.js';

const grid = makeGrid(JSON.parse(readFileSync(new URL('../data/sic_19980315.json', import.meta.url))));
const mesh = generateMesh(buildDomain(grid), { h: 50e3 });

test('renumbering keeps every triangle, its orientation and its values', () => {
  const x = Float64Array.from(mesh.x), y = Float64Array.from(mesh.y), tri = Uint32Array.from(mesh.tri);
  const ne = tri.length / 3;
  const cx = e => (x[tri[3 * e]] + x[tri[3 * e + 1]] + x[tri[3 * e + 2]]) / 3;
  const cy = e => (y[tri[3 * e]] + y[tri[3 * e + 1]] + y[tri[3 * e + 2]]) / 3;
  // per-element values: the triangle's own centre, to check they travel with it
  const ex = Float64Array.from({ length: ne }, (_, e) => cx(e)), ey = Float64Array.from({ length: ne }, (_, e) => cy(e));
  const area = e => (x[tri[3 * e + 1]] - x[tri[3 * e]]) * (y[tri[3 * e + 2]] - y[tri[3 * e]])
    - (x[tri[3 * e + 2]] - x[tri[3 * e]]) * (y[tri[3 * e + 1]] - y[tri[3 * e]]);
  let A0 = 0; for (let e = 0; e < ne; e++) A0 += area(e);
  const before = new Set(Array.from({ length: ne }, (_, e) => `${cx(e)},${cy(e)}`));

  const order = spatialOrder(x, y, tri);
  assert.deepEqual(Array.from(order.nodes).sort((a, b) => a - b), Array.from({ length: x.length }, (_, i) => i));
  applyOrder(order, tri, [x, y], [ex, ey]);

  let A1 = 0;
  for (let e = 0; e < ne; e++) {
    assert.ok(area(e) > 0, 'counter-clockwise');
    A1 += area(e);
    assert.ok(before.has(`${cx(e)},${cy(e)}`), 'same triangle');
    assert.equal(ex[e], cx(e)); assert.equal(ey[e], cy(e));
  }
  assert.ok(Math.abs(A1 - A0) < 1e-9 * A0);
});

test('after renumbering, consecutive triangles are neighbours on the map', () => {
  const x = Float64Array.from(mesh.x), y = Float64Array.from(mesh.y), tri = Uint32Array.from(mesh.tri);
  const ne = tri.length / 3;
  // average index distance between the nodes of a triangle: small = cache friendly
  const spread = () => { let s = 0; for (let e = 0; e < ne; e++) {
    const a = tri[3 * e], b = tri[3 * e + 1], c = tri[3 * e + 2];
    s += Math.max(a, b, c) - Math.min(a, b, c); } return s / ne; };
  const s0 = spread();
  applyOrder(spatialOrder(x, y, tri), tri, [x, y], []);
  const s1 = spread();
  assert.ok(s1 < s0 / 2 && s1 < 0.05 * x.length, `node spread ${s0.toFixed(0)} -> ${s1.toFixed(0)} of ${x.length}`);
});
