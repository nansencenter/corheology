// Voronoi cells inside a fixed outline (src/mesh/outline.js, src/mesh/voronoi.js,
// src/mesh/flips.js).
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { buildDomain } from '../src/geo/domain.js';
import { buildFunnel } from '../src/geo/idealized.js';
import { generateMesh, CLOSED, OPEN } from '../src/mesh/generate.js';
import { createOutline, GAP } from '../src/mesh/outline.js';
import { triangulate, cellPolygons } from '../src/mesh/voronoi.js';
import { next, prev, changeNodes } from '../src/mesh/flips.js';

const arctic = buildDomain(makeGrid(JSON.parse(readFileSync(new URL('../data/sic_19980315.json', import.meta.url)))));
// a square, L wide; its right side is open water
const square = L => ({ rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', 'open', 'closed', 'closed'], sharp: true }] });

// repeatable random numbers, −1..1
function random(seed) {
  let s = seed;
  return () => { s = (s * 16807) % 2147483647; return 2 * s / 2147483647 - 1; };
}
// nodes in the order of the nodal scheme: outline first
function start(domain, h) {
  const mesh = generateMesh(domain, { h }), outline = createOutline(mesh, h);
  return { mesh, outline, x: Float64Array.from(outline.order, i => mesh.x[i]), y: Float64Array.from(outline.order, i => mesh.y[i]) };
}
// move the interior nodes by up to d in x and y, but not into the outline; push(x, y): and by that in y
function shake(x, y, outline, d, rand, push = () => 0) {
  for (let i = outline.no; i < x.length; i++) {
    const X = x[i] + d * rand(), Y = y[i] + d * rand() + push(x[i], y[i]);
    if (!outline.meets(x[i], y[i], X, Y)) { x[i] = X; y[i] = Y; }
  }
}

test('while nodes move, the cells fill the domain and no piece of the outline is lost', () => {
  // at 100 km many straits and peninsulas are narrower than a triangle
  for (const [name, domain, h] of [['Arctic', arctic, 50e3], ['Arctic', arctic, 100e3], ['funnel', buildFunnel(), 20e3]]) {
    const { x, y, outline } = start(domain, h), { no, from, to } = outline, rand = random(1);
    for (let step = 0; step < 15; step++) {
      if (step) shake(x, y, outline, 0.3 * h, rand);
      const m = triangulate(x, y, outline), at = `${name}, ${h / 1e3} km, step ${step}`;
      assert.ok(Math.abs(m.total / outline.area - 1) < 1e-12, `${at}: domain area changed by ${m.total / outline.area - 1}`);
      assert.ok(Math.abs(m.area.reduce((s, a) => s + a, 0) / m.total - 1) < 1e-12, `${at}: sum of the cells`);
      for (let i = no; i < x.length; i++) assert.ok(m.area[i] > 0, `${at}: cell ${i} has area ${m.area[i]}`);
      const sides = new Set();
      for (let k = 0; k < m.tri.length; k += 3)
        for (let q = 0; q < 3; q++) sides.add(m.tri[k + q] * x.length + m.tri[k + (q + 1) % 3]);
      for (let k = 0; k < from.length; k++) assert.ok(sides.has(from[k] * x.length + to[k]), `${at}: outline edge ${k}`);
    }
  }
});

test('cell areas are those of the true Voronoi cells, cut off at the outline', () => {
  const L = 300e3, { x, y, outline } = start(square(L), 20e3), n = x.length, rand = random(2);
  for (let k = 0; k < 10; k++) shake(x, y, outline, 5e3, rand);
  const { area } = triangulate(x, y, outline);
  let worst = 0;
  for (let i = outline.no; i < n; i++) {
    // cut the square along the bisector with every other node
    let cell = [[0, 0], [L, 0], [L, L], [0, L]];
    for (let j = 0; j < n && cell.length; j++) {
      if (j === i) continue;
      const side = ([px, py]) => (px - (x[i] + x[j]) / 2) * (x[j] - x[i]) + (py - (y[i] + y[j]) / 2) * (y[j] - y[i]);
      cell = cell.flatMap((p, k) => {
        const q = cell[(k + 1) % cell.length], a = side(p), b = side(q), t = a / (a - b);
        const cut = a > 0 !== b > 0 ? [[p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]] : [];
        return a > 0 ? cut : [p, ...cut];
      });
    }
    const A = cell.reduce((s, p, k) => { const q = cell[(k + 1) % cell.length]; return s + (p[0] * q[1] - q[0] * p[1]) / 2; }, 0);
    worst = Math.max(worst, Math.abs(area[i] / A - 1));
  }
  assert.ok(worst < 1e-9, `largest relative difference ${worst}`);
});

test('no cell jumps when the triangulation flips an edge', () => {
  // a vortex: the inner nodes turn faster than the outer ones, and slide past them
  const h = 20e3, L = 600e3, R = 0.4 * L, { x, y, outline } = start(square(L), h), n = x.length;
  let m = triangulate(x, y, outline), flips = 0, jump = 0;
  for (let step = 0; step < 300; step++) {
    for (let i = outline.no; i < n; i++) {
      const X = x[i] - L / 2, Y = y[i] - L / 2, r = Math.hypot(X, Y);
      const a = r < R ? 0.002 * (1 - (r / R) ** 2) ** 2 : 0;       // angle; at most 0.008 h per step
      x[i] = L / 2 + X * Math.cos(a) - Y * Math.sin(a); y[i] = L / 2 + X * Math.sin(a) + Y * Math.cos(a);
    }
    const old = m;
    m = triangulate(x, y, outline);
    for (let i = outline.no; i < n; i++) {
      jump = Math.max(jump, Math.abs(m.area[i] / old.area[i] - 1));
      if (m.nb.start[i + 1] - m.nb.start[i] !== old.nb.start[i + 1] - old.nb.start[i]) flips++;
    }
  }
  assert.ok(flips > 100, `${flips} cells got more or fewer neighbours`);
  assert.ok(jump < 0.02, `a cell changed by ${(100 * jump).toFixed(1)} % in one step`);
});

// Is the kept triangulation m of the nodes (x, y) sound, and the same as a new one?
function checkKept(m, x, y, outline, at) {
  const { tri, twin, nb: { start, list } } = m, n = x.length, w = triangulate(x, y, outline);
  const pairs = new Set(), found = [], sort = all => [...all].sort((a, b) => a - b);
  for (let e = 0; e < tri.length; e++) {
    const a = tri[e], b = tri[next(e)], o = twin[e];
    pairs.add(a * n + b).add(b * n + a);
    if (o >= 0) assert.ok(twin[o] === e && tri[o] === b, `${at}: half-edge ${e} and its twin`);
    else assert.ok(outline.edge(a, b) >= 0, `${at}: ${a}–${b} is no edge of the outline`);
  }
  for (let i = 0; i < n; i++) for (let q = start[i]; q < start[i + 1]; q++) found.push(i * n + list[q]);
  assert.deepEqual(sort(found), sort(pairs), `${at}: list of neighbours`);
  // The edges, but for those of cells that only touch at a corner: among nodes on a
  // circle, any edge is as good. The common side of two cells has the length
  // (cot + cot) / 2 × that of the edge, with the two angles that face it
  const edges = ({ tri, twin }) => {
    const cot = e => {
      const [a, b, c] = [tri[e], tri[next(e)], tri[prev(e)]], ax = x[a] - x[c], ay = y[a] - y[c], bx = x[b] - x[c], by = y[b] - y[c];
      return (ax * bx + ay * by) / (ax * by - ay * bx);
    };
    return sort([...tri.keys()].filter(e => twin[e] < 0 || cot(e) + cot(twin[e]) > 1e-6).map(e => tri[e] * n + tri[next(e)]));
  };
  assert.deepEqual(edges(m), edges(w), `${at}: edges`);
  for (let i = 0; i < n; i++) assert.ok(Math.abs(m.area[i] - w.area[i]) < 1e-12 * outline.h ** 2, `${at}: cell ${i}`);
}
// A square with a needle of land, 5 km wide at its base: Delaunay edges run across it, and many
// pieces of its coast have to be put back. The nodes are pushed against it from both sides
const S = 600e3, needle = { rings: [{
  pts: [[0, 0], [S, 0], [S, S], [0, S], [0, 0.504 * S], [0.7 * S, 0.5 * S], [0, 0.496 * S]],
  type: ['closed', 'open', 'closed', 'closed', 'closed', 'closed', 'closed'], sharp: true,
}] };
const cases = [['Arctic', arctic, 50e3], ['Arctic', arctic, 100e3], ['funnel', buildFunnel(), 20e3],
  ['needle', needle, 20e3, (x, y) => (y < 0.5 * S ? 1e3 : -1e3)]];

test('a triangulation that is kept while the nodes move is the same as a new one', () => {
  for (const [name, domain, h, push] of cases) {
    const { x, y, outline } = start(domain, h), rand = random(4);
    let m = triangulate(x, y, outline), changed = 0;
    assert.equal(m.kept, false);
    for (let step = 1; step <= 20; step++) {
      const old = m, far = step === 20, at = `${name}, ${h / 1e3} km, step ${step}`;
      shake(x, y, outline, (far ? 0.4 : 0.03) * h, rand, push);
      m = triangulate(x, y, outline, old);
      checkKept(m, x, y, outline, at);
      // made anew only if the nodes move so far that triangles turn over; at the needle some get too close
      if (!push) assert.equal(m.kept, !far, at);
      if (!far && m.tri.some((i, e) => i !== old.tri[e])) changed++;
    }
    assert.ok(changed > 5, `${name}: edges flipped in ${changed} steps`);
  }
});

test('with nodes added and removed, the kept triangulation is the same as a new one', () => {
  for (const [name, domain, h] of cases) {
    let { x, y, outline } = start(domain, h), m = triangulate(x, y, outline), added = 0, removed = 0;
    const { no } = outline, rand = random(5);
    for (let round = 0; round < 6; round++) {
      // a third of the interior nodes goes, also neighbours and nodes at the coast; in the last round nearly all
      let n = 0;
      const number = Int32Array.from(x, (_, i) => (i >= no && rand() < (round < 5 ? -0.33 : 0.9) ? -1 : n++)), stays = (_, i) => number[i] >= 0;
      const less = changeNodes(m, x, y, number);
      removed += x.length - n;
      x = x.filter(stays); y = y.filter(stays);
      m = triangulate(x, y, outline, less);
      assert.ok(m.kept);
      checkKept(m, x, y, outline, `${name}, ${h / 1e3} km, round ${round}, nodes removed`);

      // new nodes in the middle of long edges, at most one per triangle
      const split = [], used = new Set(), to = e => m.tri[next(e)];
      for (let e = 0; e < m.tri.length; e++) {
        const o = m.twin[e], both = [(e / 3) | 0, (o / 3) | 0];
        if (o < e || Math.hypot(x[m.tri[e]] - x[to(e)], y[m.tri[e]] - y[to(e)]) < 1.4 * h || both.some(t => used.has(t))) continue;
        both.forEach(t => used.add(t)); split.push(e);
      }
      added += split.length;
      const middle = arr => Float64Array.from([...arr, ...split.map(e => (arr[m.tri[e]] + arr[to(e)]) / 2)]);
      const more = changeNodes(m, x, y, Int32Array.from(x, (_, i) => i), split);
      x = middle(x); y = middle(y);
      m = triangulate(x, y, outline, more);
      assert.ok(m.kept);
      checkKept(m, x, y, outline, `${name}, ${h / 1e3} km, round ${round}, nodes added`);
      assert.ok(Math.abs(m.total / outline.area - 1) < 1e-12, `${name}: domain area`);
    }
    assert.ok(added > 100 && removed > 100, `${name}: ${added} nodes added, ${removed} removed`);
  }
});

test('the polygons for drawing have the areas of the cells; each side is drawn once', () => {
  const { x, y, outline } = start(arctic, 50e3), { no } = outline, rand = random(3);
  for (let k = 0; k < 5; k++) shake(x, y, outline, 15e3, rand);
  const m = triangulate(x, y, outline), { start: s, px, py, side } = cellPolygons(x, y, m, outline);
  assert.equal(s[no], 0, 'none for outline nodes');
  let pairs = 0;                                           // neighbours, not both on the outline
  for (let i = no; i < x.length; i++)
    for (let q = m.nb.start[i]; q < m.nb.start[i + 1]; q++) if (m.nb.list[q] < no || m.nb.list[q] > i) pairs++;
  assert.equal(side.reduce((a, b) => a + b, 0), pairs, 'one side per pair of neighbours');
  for (let i = outline.no; i < x.length; i++) {
    let A = 0;
    for (let k = s[i]; k < s[i + 1]; k++) {
      const q = k + 1 < s[i + 1] ? k + 1 : s[i];
      A += ((px[k] - x[i]) * (py[q] - y[i]) - (px[q] - x[i]) * (py[k] - y[i])) / 2;
    }
    assert.ok(Math.abs(A / m.area[i] - 1) < 1e-3, `cell ${i}: polygon ${A}, area ${m.area[i]} m²`);
  }
});

test('the coast stops nodes at a distance; at the open boundary they leave', () => {
  const h = 20e3, L = 300e3, { outline: o } = start(square(L), h), gap = GAP * h, m = L / 2;
  assert.equal(o.meets(m, 2 * gap, m + 1, 1.5 * gap), 0, 'still far enough');
  assert.equal(o.meets(m, 2 * gap, m, 0.9 * gap), CLOSED, 'too close to the coast');
  assert.equal(o.meets(m, 2 * gap, m, -5 * gap), CLOSED, 'beyond the coast');
  assert.equal(o.meets(m, 0.5 * gap, m + gap, 0.5 * gap), 0, 'along the coast');
  assert.equal(o.meets(m, 0.5 * gap, m, 0.6 * gap), 0, 'away from the coast');
  assert.equal(o.meets(L - 2 * gap, m, L - 0.9 * gap, m), OPEN, 'at the open boundary');
  assert.equal(o.meets(L - 2 * gap, 2 * gap, L + gap, -gap), CLOSED, 'out at the corner: the coast wins');
  assert.ok(o.near(m, 0.9 * gap) && !o.near(m, 1.1 * gap));
  assert.ok(o.type.includes(CLOSED) && o.type.includes(OPEN));
});
