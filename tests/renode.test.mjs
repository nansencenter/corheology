// Adding and removing nodes in the nodal scheme (src/mesh/renode.js).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { generateMesh } from '../src/mesh/generate.js';
import { createOutline } from '../src/mesh/outline.js';
import { triangulate } from '../src/mesh/voronoi.js';
import { renode } from '../src/mesh/renode.js';

const h = 20e3, L = 600e3;
const square = { rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', 'open', 'closed', 'closed'], sharp: true }] };
const mesh = generateMesh(square, { h }), outline = createOutline(mesh, h), { no } = outline;

// nodes of the square, moved by the map (x, y) -> [x, y]; ice(x, y, A) -> [a, V, d]
// of a node with cell area A: ice area, volume, and a property of the ice, such as damage
function nodes(map, ice, keep = () => true) {
  const at = outline.order.filter((i, k) => k < no || keep(mesh.x[i], mesh.y[i]))
    .map((i, k) => (k < no ? [mesh.x[i], mesh.y[i]] : map(mesh.x[i], mesh.y[i])));
  const x = Float64Array.from(at, p => p[0]), y = Float64Array.from(at, p => p[1]), m = triangulate(x, y, outline);
  const [a, V, d, u, v, us, vs] = Array.from({ length: 7 }, () => new Float64Array(x.length));
  for (let i = no; i < x.length; i++) [a[i], V[i], d[i] = 0] = ice(x[i], y[i], m.area[i]);
  return { x, y, u, v, us, vs, a, V, rstate: { d }, mesh: m };
}
const sum = arr => arr.reduce((s, v) => s + v, 0);

// renode until nothing changes, with a check after every pass
function renodeAll(s, check = () => {}, opts = {}) {
  const count = { passes: 0, inserted: 0, removed: 0 };
  for (let r; (r = renode(s, s.mesh, outline, opts)); s = r) {
    assert.ok(++count.passes < 100, 'renoding ends');
    count.inserted += r.inserted; count.removed += r.removed;
    const { area } = triangulate(r.x, r.y, outline);
    assert.ok(r.mesh.kept && r.mesh.area.every((A, i) => Math.abs(A - area[i]) < 1e-9 * h * h), `pass ${count.passes}: cells as in a new triangulation`);
    check(s, r);
  }
  return { ...s, ...count };
}

// lengths of the edges, × h, between nodes i < j
function* edges({ x, y, mesh: { nb } }) {
  for (let i = 0; i < x.length; i++) for (let q = nb.start[i]; q < nb.start[i + 1]; q++) {
    const j = nb.list[q];
    if (j > i) yield { i, j, l: Math.hypot(x[i] - x[j], y[i] - y[j]) / h };
  }
}

test('renoding restores the spacing and conserves ice; the outline stays', () => {
  // squeezed in the middle of the square, stretched towards its sides
  const f = x => x + 0.6 * L / (2 * Math.PI) * Math.sin(2 * Math.PI * x / L);
  // patchy ice, with holes
  const c = (x, y) => Math.max(0, 0.7 + 0.6 * Math.sin(x / 31e3) * Math.sin(y / 23e3));
  const s0 = nodes((x, y) => [f(x), f(y)], (x, y, A) => [Math.min(1, c(x, y)) * A, 2 * c(x, y) * A, c(x, y) > 0 ? 0.6 + 0.3 * Math.sin(x / 17e3) : 0]);
  const l0 = [...edges(s0)].map(e => e.l);
  assert.ok(Math.min(...l0) < 0.4 && Math.max(...l0) > 2, 'there is something to do');

  const s = renodeAll(s0, (old, r) => {
    for (const k of ['a', 'V']) {
      assert.ok(Math.abs(sum(r[k]) / sum(old[k]) - 1) < 1e-13, `${k}: ${sum(r[k])} from ${sum(old[k])}`);
      assert.ok(r[k].every(v => v >= 0), `${k} >= 0`);
    }
    const damaged = q => q.rstate.d.reduce((p, d, i) => p + d * q.a[i], 0), { d } = r.rstate;
    assert.ok(Math.abs(damaged(r) / damaged(old) - 1) < 1e-13, `damage × ice area: ${damaged(r)} from ${damaged(old)}`);
    assert.ok(d.length === r.x.length && d.every((v, i) => (r.a[i] > 0 ? v > 0.3 - 1e-12 && v < 0.9 + 1e-12 : v === 0)), 'the damage stays between the smallest and the largest');
    for (let i = 0; i < no; i++) assert.ok(r.x[i] === s0.x[i] && r.y[i] === s0.y[i] && r.a[i] === 0 && r.V[i] === 0, `outline node ${i}`);
    assert.ok(r.old.length === r.x.length && r.old.filter(i => i < 0).length === r.inserted, 'new nodes have no old number');
    assert.ok(r.old.every((i, k) => i < 0 || (r.x[k] === old.x[i] && r.y[k] === old.y[i])), 'the others are where they were');
  });
  assert.ok(s.inserted > 50 && s.removed > 50, `${s.inserted} nodes added, ${s.removed} removed`);
  for (const { i, j, l } of edges(s)) {
    assert.ok(l >= 0.5 || i < no, `nodes ${i} and ${j} are ${l} h apart`);
    if (l <= 1.8 || (outline.edge(i, j) >= 0 || outline.edge(j, i) >= 0)) continue;
    // a longer edge may stay only where a new node would be too close to another one
    const X = (s.x[i] + s.x[j]) / 2, Y = (s.y[i] + s.y[j]) / 2;
    assert.ok(outline.near(X, Y) || s.x.some((x, k) => Math.hypot(x - X, s.y[k] - Y) < 0.6 * h), `edge ${i}-${j}: ${l} h`);
  }
});

test('within the ice, uniform ice stays uniform', () => {
  // squeezed around the centre, stretched in a ring around that
  const R = 0.4 * L, map = (x, y) => {
    const X = x - L / 2, Y = y - L / 2, r = Math.hypot(X, Y) / R, f = r < 1 ? 0.35 + 0.65 * r * r : 1;
    return [L / 2 + f * X, L / 2 + f * Y];
  };
  const s = renodeAll(nodes(map, (x, y, A) => [0.7 * A, 1.4 * A]));
  assert.ok(s.inserted > 20 && s.removed > 20, `${s.inserted} nodes added, ${s.removed} removed`);
  for (let i = no; i < s.x.length; i++) {
    const c = s.a[i] / s.mesh.area[i], H = s.V[i] / s.mesh.area[i];
    assert.ok(Math.abs(c - 0.7) < 1e-9 && Math.abs(H - 1.4) < 1e-9, `node ${i}: concentration ${c}, thickness ${H}`);
  }
});

test('where ice has receded, new nodes are open water and the ice stays where it is', () => {
  // water on the left, then a gap without nodes, then ice: 50–80 % in cells of
  // normal size (about 0.87 h²), looser in the large cells next to the gap
  const gap = [150e3, 300e3], ice = 0.5 * h * h;
  const s0 = nodes((x, y) => [x, y], (x, y, A) => (x > gap[1] ? [Math.min(0.8 * A, ice), Math.min(1.6 * A, 2 * ice)] : [0, 0]),
    x => x < gap[0] || x > gap[1]);
  const top = s => { let c = 0; for (let i = no; i < s.x.length; i++) c = Math.max(c, s.a[i] / s.mesh.area[i]); return c; };
  const s = renodeAll(s0);
  assert.ok(s.inserted > 100 && s.removed === 0, `${s.inserted} nodes added, ${s.removed} removed`);
  for (const { i, j, l } of edges(s)) assert.ok(l < 2, `nodes ${i} and ${j} are ${l} h apart`);
  // the first new nodes may get what no longer fits into the cells at the ice edge
  let near = 0, far = 0;
  for (let i = no; i < s.x.length; i++) {
    if (s.x[i] < gap[1] - 1.5 * h) far += s.a[i]; else if (s.x[i] <= gap[1]) near += s.a[i];
  }
  assert.ok(near < 0.01 * sum(s0.a), `${(100 * near / sum(s0.a)).toFixed(2)} % of the ice went into the gap`);
  assert.equal(far, 0, 'no ice further than one cell from the ice edge');
  assert.ok(Math.abs(sum(s.a) / sum(s0.a) - 1) < 1e-13 && Math.abs(sum(s.V) / sum(s0.V) - 1) < 1e-13, 'conserved');
  assert.ok(top(s) < 0.8 + 1e-9, `concentration up to ${top(s)}`);
});

test('a domain without any interior node fills up', () => {
  // at first, all three nodes of a triangle are on the outline, and all its edges too long
  const s = renodeAll(nodes((x, y) => [x, y], () => [0, 0], () => false));
  assert.ok(s.x.length > 0.7 * mesh.x.length, `${s.x.length} nodes, ${mesh.x.length} in a new mesh`);
  for (const { i, j, l } of edges(s)) assert.ok(l < 2, `nodes ${i} and ${j} are ${l} h apart`);
});

test('close limits: a node that was just added is not removed again', () => {
  const s = renodeAll(nodes((x, y) => [x, y], (x, y, A) => [A, A]), () => {}, { minEdge: 0.9, maxEdge: 1.2 });
  assert.ok(s.passes < 20 && s.inserted < 500, `${s.passes} passes, ${s.inserted} nodes added, ${s.removed} removed`);
});

test('nothing happens while the spacing is good', () => {
  const s = nodes((x, y) => [x, y], (x, y, A) => [A, A]);
  assert.equal(renode(s, s.mesh, outline), null);
});
