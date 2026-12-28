// Exchange of ice between neighbouring cells in the nodal scheme
// (src/mesh/exchange.js). Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { generateMesh } from '../src/mesh/generate.js';
import { createOutline } from '../src/mesh/outline.js';
import { triangulate } from '../src/mesh/voronoi.js';
import { exchange } from '../src/mesh/exchange.js';
import { WATER } from '../src/mesh/renode.js';

const h = 20e3, L = 600e3;
const square = { rings: [{ pts: [[0, 0], [L, 0], [L, L], [0, L]], type: ['closed', 'open', 'closed', 'closed'], sharp: true }] };
const mesh = generateMesh(square, { h }), outline = createOutline(mesh, h), { no } = outline;
const X = Float64Array.from(outline.order, i => mesh.x[i]), Y = Float64Array.from(outline.order, i => mesh.y[i]);
const old = triangulate(X, Y, outline), n = X.length;
const sum = arr => arr.reduce((s, v) => s + v, 0);
const fromCentre = i => Math.hypot(X[i] - L / 2, Y[i] - L / 2);
function random(seed) {                                    // repeatable, 0..1
  let s = seed;
  return () => { s = (s * 16807) % 2147483647; return s / 2147483647; };
}

// The interior nodes get ice(i) -> [concentration, thickness] and move to to(i) -> [x, y];
// nodes with gone(i) leave the domain. Returns the nodes after the move, before (a0, V0)
// and after (a, V) the exchange, their new cells, and their numbers before the move.
function moved(ice, to, gone = () => false) {
  const was = [], number = new Int32Array(n).fill(-1);
  for (let i = 0; i < n; i++) if (!gone(i)) { number[i] = was.length; was.push(i); }
  const at = was.map(i => (i < no ? [X[i], Y[i]] : to(i))), c = was.map(i => (i < no ? [0, 0] : ice(i)));
  const x = Float64Array.from(at, p => p[0]), y = Float64Array.from(at, p => p[1]);
  const a0 = Float64Array.from(c, (p, k) => p[0] * old.area[was[k]]), V0 = Float64Array.from(c, (p, k) => p[1] * old.area[was[k]]);
  const s = { x, y, a: a0.slice(), V: V0.slice() };
  exchange(s, old, number, outline);
  return { ...s, a0, V0, was, mesh: triangulate(x, y, outline) };
}

// the same linear flow, per step, for all nodes near the centre; none at the outline
const flow = ([xx, xy, yx, yy]) => i => {
  const x = X[i] - L / 2, y = Y[i] - L / 2, f = Math.max(0, Math.min(1, (0.45 * L - fromCentre(i)) / (0.15 * L)));
  return [X[i] + f * (xx * x + xy * y), Y[i] + f * (yx * x + yy * y)];
};
const centre = s => s.was.flatMap((i, k) => (fromCentre(i) < 0.3 * L - 2 * h ? [k] : []));

test('in a linear flow, uniform ice changes only by opening and closing', t => {
  const some = i => i >= no && i % 40 === 7, none = () => false, { start, list } = old.nb;
  for (const [name, G, gone] of [['shear', [0, 0.006, 0, 0], none], ['turning', [0, -0.006, 0.006, 0], none],
    ['shear and opening', [0.004, 0.005, -0.002, 0.001], none], ['shear and closing', [-0.004, 0.001, 0.004, -0.003], none],
    ['shear, some nodes leave', [0, 0.006, 0, 0], some]]) {
    const s = moved(() => [0.8, 1.6], flow(G), gone), J = (1 + G[0]) * (1 + G[3]) - G[1] * G[2];   // J: area, after / before
    let without = 0, worst = 0;
    for (const k of centre(s)) {
      // a cell next to a node that left gains water: not uniform any more
      if (list.subarray(start[s.was[k]], start[s.was[k] + 1]).some(gone)) continue;
      const off = (v, v0) => Math.abs(v / s.mesh.area[k] * J / v0 - 1);
      without = Math.max(without, off(s.a0[k], 0.8));
      worst = Math.max(worst, off(s.a[k], 0.8), off(s.V[k], 1.6));
    }
    t.diagnostic(`${name}: off by ${worst.toExponential(1)}, without exchange ${without.toExponential(1)}`);
    if (name !== 'turning') assert.ok(without > 8e-4, `${name}: the cells change their shape, by ${without}`);
    assert.ok(worst < 1e-6, `${name}: off by ${worst}, without exchange ${without}`);
  }
});

test('no cell gets denser or thicker than its neighbours were', () => {
  const rand = random(1), ice = Array.from({ length: n }, () => { const c = 0.2 + 0.8 * rand(); return [c, c * (0.5 + 2 * rand())]; });
  const s = moved(i => ice[i], flow([0, 0.01, 0, 0])), { start, list } = old.nb;
  let changed = 0;
  for (const k of centre(s)) for (const [q, v, v0] of [[0, s.a, s.a0], [1, s.V, s.V0]]) {
    const i = s.was[k], around = [i, ...list.subarray(start[i], start[i + 1])].map(j => ice[j][q]);
    const now = v[k] / s.mesh.area[k];
    assert.ok(now > Math.min(...around) * (1 - 1e-5) && now < Math.max(...around) * (1 + 1e-5),
      `cell ${k}: ${now}, before ${ice[i][q]}, around it ${Math.min(...around)} to ${Math.max(...around)}`);
    if (Math.abs(v[k] / v0[k] - 1) > 1e-4) changed++;
  }
  assert.ok(changed > 100, `${changed} values changed`);
});

test('however far nodes move, ice is conserved and stays out of open water', () => {
  for (const [far, leave] of [[0.1, 0], [0.5, 0.02], [2, 0.05]]) {
    const rand = random(2), ice = Array.from({ length: n }, () => { const c = Math.max(0, 1.4 * rand() - 0.4); return [c, 2 * c]; });
    ice[no + 7] = [0.9 * WATER, 0.9 * WATER];              // so little ice counts as water
    const to = Array.from({ length: n }, (_, i) => {
      const x = X[i] + far * h * (2 * rand() - 1), y = Y[i] + far * h * (2 * rand() - 1);
      return i < no || outline.meets(X[i], Y[i], x, y) ? [X[i], Y[i]] : [x, y];
    });
    const lost = to.map((_, i) => i >= no && i !== no + 7 && rand() < leave);
    const s = moved(i => ice[i], i => to[i], i => lost[i]), at = `moves up to ${far} h`;
    let changed = 0;
    for (const [v, v0] of [[s.a, s.a0], [s.V, s.V0]]) {
      assert.ok(Math.abs(sum(v) / sum(v0) - 1) < 1e-13, `${at}: ${sum(v)} from ${sum(v0)}`);
      s.was.forEach((i, k) => {
        if (i < no || ice[i][0] < WATER) assert.equal(v[k], v0[k], `${at}: water ${k} stays as it is`);
        else assert.ok(v[k] > 0.4999 * v0[k], `${at}: cell ${k} keeps at least half of its ice`);
        if (v[k] !== v0[k]) changed++;
      });
    }
    assert.ok(changed > 0.5 * n, `${at}: ${changed} values changed`);
  }
});
