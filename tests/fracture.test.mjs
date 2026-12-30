// Does the mesh steer the fractures? A square floe is squeezed between two walls until it breaks,
// with BBM in both schemes, and with damage at the edges in the nodal scheme. The ice stays the same, only
// the nodes under it are turned or replaced. The fractures should keep their direction and their place.
// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import Delaunator from '../src/vendor/delaunator.js';
import { generateMesh, CLOSED, OPEN } from '../src/mesh/generate.js';
import { createModel } from '../src/model/model.js';
import { createNodalModel } from '../src/model/nodal.js';
import { byId, paramValues } from '../src/rheology/index.js';

const bbm = byId('bbm'), p = paramValues(bbm), h = 10e3, L = 500e3;   // spacing of the nodes, side of the floe, m
const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
const atEdges = (mesh, ice, inside, rheology, opts) => createNodalModel(mesh, ice, inside, rheology, { ...opts, damageAt: 'edges' });

// Points around (0, 0) that cover the floe however they are turned
const R = 0.75 * L;
function regular() {                                       // equal triangles, one side along x
  const out = [], row = h * Math.sqrt(3) / 2;
  for (let j = -50; j <= 50; j++) for (let i = -80; i <= 80; i++) out.push([(i + (j & 1) / 2) * h, j * row]);
  return out.filter(([x, y]) => Math.hypot(x, y) < R);
}
function scattered(seed) {                                 // placed at random, as in the app
  const D = 2 * R + 4 * h, m = generateMesh({ rings: [{ pts: [[0, 0], [D, 0], [D, D], [0, D]], type: Array(4).fill('closed'), sharp: true }] }, { h, seed });
  return Array.from(m.x, (x, i) => [x - D / 2, m.y[i] - D / 2]).filter(([x, y]) => Math.hypot(x, y) < R);
}

// Mesh of the floe |x|, |y| < L/2 with these points in it, turned by `turn` degrees. Walls below and above, free
// sides left and right. A straight row of nodes along the free sides gives the ice a straight side in both schemes
function floe(points, turn) {
  const x = [], y = [], bnd = [], put = (X, Y, type) => { x.push(X); y.push(Y); bnd.push(type); }, n = Math.round(L / h);
  for (let k = 0; k < n; k++) put(k * h - L / 2, -L / 2, CLOSED);
  for (let k = 0; k < n; k++) put(L / 2, k * h - L / 2, k ? OPEN : CLOSED);
  for (let k = 0; k < n; k++) put(L / 2 - k * h, L / 2, CLOSED);
  for (let k = 0; k < n; k++) put(-L / 2, L / 2 - k * h, k ? OPEN : CLOSED);
  const edges = bnd.flatMap((_, i) => [i, (i + 1) % bnd.length]), edgeType = bnd.map((t, i) => (t === OPEN || bnd[(i + 1) % bnd.length] === OPEN ? OPEN : CLOSED));
  for (const side of [-1, 1]) for (let k = 0; k < n; k++) put(side * (L / 2 - 0.85 * h), (k + 0.5) * h - L / 2, 0);
  const c = Math.cos(turn * Math.PI / 180), s = Math.sin(turn * Math.PI / 180);
  for (const [a, b] of points) {
    const X = c * a - s * b, Y = s * a + c * b;
    if (Math.abs(X) < L / 2 - 1.5 * h && Math.abs(Y) < L / 2 - 0.5 * h) put(X, Y, 0);
  }
  const all = new Delaunator(Float64Array.from(x.flatMap((X, i) => [X, y[i]]))).triangles, tri = [];
  for (let q = 0; q < all.length; q += 3) {
    const [i, j, k] = all.subarray(q, q + 3), A = (x[j] - x[i]) * (y[k] - y[i]) - (x[k] - x[i]) * (y[j] - y[i]);
    if (Math.abs(A) > 1e-6 * h * h) tri.push(i, ...(A > 0 ? [j, k] : [k, j]));   // counter-clockwise; none between nodes in a line
  }
  return { x: Float64Array.from(x), y: Float64Array.from(y), bnd: Uint8Array.from(bnd), tri: Uint32Array.from(tri),
    edges: Uint32Array.from(edges), edgeType: Uint8Array.from(edgeType), h, inside: (X, Y) => Math.max(Math.abs(X), Math.abs(Y)) < L / 2 };
}

// The walls of the model cannot move. Instead the ice feels an even compression along y in addition to its own motion,
// and the widening ν × as large that goes with it: the same as walls that approach each other
const RATE = 1e-8;                                         // 1/s
const squeezing = f => ctx => {
  for (let e = 0; e < ctx.ne; e++) { ctx.exx[e] += p.nu * RATE; ctx.eyy[e] -= RATE; }
  f(ctx);
};
const squeezed = { ...bbm, id: 'bbm, squeezed', stress: squeezing(bbm.stress), edgeStress: squeezing(bbm.edgeStress) };

// Squeeze for two hours; the floe breaks after about 100 minutes. Returns the largest load, Pa, and per element
// or cell its place, area and damage
function squeeze(create, mesh, thick = () => 1, params = p) {
  const { x, y, tri } = mesh, centre = e => [x, y].map(q => (q[tri[3 * e]] + q[tri[3 * e + 1]] + q[tri[3 * e + 2]]) / 3), ne = tri.length / 3;
  const ice = { c: new Float64Array(ne).fill(1), h: Float64Array.from({ length: ne }, (_, e) => thick(...centre(e))) };
  const m = create(mesh, ice, mesh.inside, squeezed, { h, params, remeshOn: false }), s = m.state, elements = create === createModel;
  let load = 0;
  for (let k = 0; k < 8; k++) {
    m.step(900, { windSpeed: 0, windDir: 0, Ca: 0, Cw: 6e-3 }, params);
    load = Math.max(load, -mean([...s.rstate.syy].filter((_, i) => s.c[i] > 0)));
  }
  const at = i => (elements ? [s.x, s.y].map(q => (q[s.tri[3 * i]] + q[s.tri[3 * i + 1]] + q[s.tri[3 * i + 2]]) / 3) : [s.x[i], s.y[i]]);
  return { load, ice: Array.from(s.c, (c, i) => ({ at: at(i), area: elements ? s.g.area[i] : s.mesh.area[i], d: s.rstate.d[i], c })).filter(q => q.c > 0) };
}

// Direction of the strongest fractures, degrees from the pressure: of all straight lines through the middle of the
// floe, those in this direction explain the largest share of the differences in damage
function direction({ ice }) {
  const inner = ice.filter(({ at }) => Math.hypot(...at) < 0.4 * L), area = inner.reduce((s, q) => s + q.area, 0), d0 = inner.reduce((s, q) => s + q.area * q.d, 0) / area;
  const share = Array.from({ length: 181 }, (_, k) => {    // directions -90..90, the positive ones lean to the right
    const a = (k - 90) * Math.PI / 180, sum = new Float64Array(100), all = new Float64Array(100);
    for (const { at: [x, y], area, d } of inner) { const line = Math.floor((x * Math.cos(a) - y * Math.sin(a)) / h + 50); sum[line] += area * (d - d0); all[line] += area; }
    return sum.reduce((s, v, q) => s + (all[q] > 0 ? v * v / all[q] : 0), 0);
  });
  let best = 105;
  for (let k = 15; k <= 165; k++) if (Math.abs(k - 90) >= 15 && share[k] > share[best]) best = k;
  const [l, m, r] = share.slice(best - 1, best + 2);
  return Math.abs(best - 90 + (l - r) / (2 * (l - 2 * m + r)));   // the top of the parabola through three values
}

// Mean damage in boxes of 25 km, and how alike two such maps are: 1 if they are the same, 0 if they have nothing in common
function boxes({ ice }) {
  const sum = new Float64Array(400), all = new Float64Array(400);
  for (const { at, area, d } of ice) { const [i, j] = at.map(v => Math.floor((v + L / 2) / 25e3)); sum[20 * j + i] += area * d; all[20 * j + i] += area; }
  return Array.from(sum, (v, k) => v / all[k]);
}
function alike(a, b) {
  const x = mean(a), y = mean(b), sum = f => a.reduce((s, _, k) => s + f(a[k] - x, b[k] - y), 0);
  return sum((u, v) => u * v) / Math.sqrt(sum(u => u * u) * sum((u, v) => v * v));
}

// The floe on a regular mesh that is turned in six ways. A line of the mesh then lies 32 to 47 degrees from the pressure
const turns = [2, 5, 8, 11, 14, 17], done = {};
function turned(create, gamma) {
  const params = { ...p, gamma }, points = regular();
  return done[create.name + gamma] ??= turns.map(turn => squeeze(create, floe(points, turn), undefined, params));
}

test('turning a regular mesh turns the fractures of the element scheme, but not those of the nodal scheme', t => {
  const theory = 2 * p.cref * Math.sqrt(p.lref / (0.65 * h)) / (1 - p.mu);   // load on the Mohr–Coulomb envelope when squeezed from two sides only
  const [e, n, m] = [createModel, createNodalModel, atEdges].map(create => {
    const runs = turned(create, p.gamma), dir = runs.map(direction), a = mean(turns), b = mean(dir);
    return { runs, dir, slope: turns.reduce((s, x, k) => s + (x - a) * (dir[k] - b), 0) / turns.reduce((s, x) => s + (x - a) ** 2, 0) };
  });
  t.diagnostic(`mesh turned by ${turns.join(', ')} degrees: fractures at ${n.dir.map(v => v.toFixed(0)).join(' ')} degrees from the pressure; damage at the edges ${m.dir.map(v => v.toFixed(0)).join(' ')}; elements ${e.dir.map(v => v.toFixed(0)).join(' ')}`);
  t.diagnostic(`they turn by ${n.slope.toFixed(2)} degrees per degree of the mesh; damage at the edges ${m.slope.toFixed(2)}; elements ${e.slope.toFixed(2)}`);
  for (const { load } of [...e.runs, ...n.runs, ...m.runs]) assert.ok(load > 0.87 * theory && load < 1.02 * theory, `breaks at ${load} Pa, expected ${theory}`);
  for (const v of [...n.dir, ...m.dir]) assert.ok(v > 30 && v < 47, `fracture ${v} degrees from the pressure`);
  for (const { slope } of [n, m]) assert.ok(Math.abs(slope) < 0.3, `nodes: ${slope} degrees per degree`);
  assert.ok(e.slope > 0.4, `elements: ${e.slope}. They break along the triangles, and the test must be able to see that`);
});

test('fractures cross at a smaller angle when ice that breaks releases only shear stress (γ = 0), in both schemes', t => {
  // In theory, for even ice: 42 and 35 degrees from the pressure (see rheology/bbm.js). With γ > 0, no clear
  // fractures form in this floe: the damage stays spread out
  for (const [name, create] of [['nodes', createNodalModel], ['elements', createModel]]) {
    const [zero, shear] = [-90, 0].map(gamma => mean(turned(create, gamma).map(direction)));
    t.diagnostic(`${name}: fractures at ${shear.toFixed(1)} degrees from the pressure, against ${zero.toFixed(1)}`);
    assert.ok(shear > 30 && shear < 36 && zero - shear > 3.5, `${name}: ${shear} and ${zero} degrees from the pressure`);
  }
});

test('the same ice breaks in the same places, whichever nodes it is on', t => {
  // thickness 1 m ± 10 %, in waves of 60 to 300 km
  let q = 7;
  const rand = () => { q = (q * 16807) % 2147483647; return q / 2147483647; };
  const waves = Array.from({ length: 60 }, () => { const k = 2 * Math.PI / (60e3 * 5 ** rand()), a = 2 * Math.PI * rand(); return [k * Math.cos(a), k * Math.sin(a), 2 * Math.PI * rand()]; });
  const thick = (x, y) => 1 + 0.1 * Math.sqrt(2 / 60) * waves.reduce((s, [a, b, c]) => s + Math.cos(a * x + b * y + c), 0);
  const one = scattered(1), meshes = [floe(one, 0), floe(one, 45), floe(scattered(2), 0)];
  const [e, n, m] = [createModel, createNodalModel, atEdges].map(create => {
    const [a, turned, other] = meshes.map(mesh => boxes(squeeze(create, mesh, thick)));
    return [alike(a, turned), alike(a, other)];
  });
  t.diagnostic(`likeness of the damage on turned nodes ${n[0].toFixed(3)}, on other nodes ${n[1].toFixed(3)}; damage at the edges ${m.map(v => v.toFixed(3)).join(', ')}; elements ${e.map(v => v.toFixed(3)).join(', ')}`);
  assert.ok(Math.min(...n) > 0.95 && Math.min(...m) > 0.9, `likeness ${n}, ${m}`);
});
