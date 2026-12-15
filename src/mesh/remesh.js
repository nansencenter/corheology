// Local remeshing of the moving (Lagrangian) mesh.
//
// As nodes move with the ice, triangles get squeezed, stretched and sheared.
// Remeshing repairs them with three local operations, each of which replaces a
// small group of triangles (a "cavity") with new triangles covering the same area:
//
//   collapse  an edge shorter than minEdge × h, or the shortest edge of a sliver
//             (an angle below sliverAngle): one node is merged into the other
//             (a fixed land node never moves or disappears)
//   split     an edge longer than maxEdge × h gets a new node at its midpoint
//   flip      the diagonal shared by two triangles is swapped when that
//             increases their smallest angle
//   trim      a sliver with an edge on the mesh outline is removed; its ice
//             goes to its neighbours (for a detached sliver, which shares no
//             edge, to the triangles at its corners)
//
// Fields on triangles are moved to the new triangles conservatively: each new
// triangle gets the overlap-area-weighted average of the old triangles it
// overlaps (exact polygon clipping). Fields listed as `conserved` (ice
// concentration c and thickness h, i.e. ice area and volume per unit area) are
// then rescaled so their totals over the cavity are unchanged to rounding.
// Other fields (rheology state such as damage) are area-weighted averages.

export const REMESH_DEFAULTS = { minEdge: 0.5, maxEdge: 1.8, minAngle: 20, sliverAngle: 10, every: 8 };

const RAD = 180 / Math.PI;

// Does the mesh need remeshing? True if an edge is outside [minEdge, maxEdge] × h
// or an angle is below minAngle, ignoring triangles whose nodes are all fixed
// (those cannot be changed).
export function needsRemesh(x, y, tri, fixed, h, o = REMESH_DEFAULTS) {
  const lmin2 = (o.minEdge * h) ** 2, lmax2 = (o.maxEdge * h) ** 2;
  const cmax = Math.cos(o.minAngle / RAD);
  for (let k = 0; k < tri.length; k += 3) {
    const a = tri[k], b = tri[k + 1], c = tri[k + 2];
    if (fixed[a] && fixed[b] && fixed[c]) continue;
    const ab = (x[b] - x[a]) ** 2 + (y[b] - y[a]) ** 2;
    const bc = (x[c] - x[b]) ** 2 + (y[c] - y[b]) ** 2;
    const ca = (x[a] - x[c]) ** 2 + (y[a] - y[c]) ** 2;
    for (const [l2, f1, f2] of [[ab, a, b], [bc, b, c], [ca, c, a]])
      if ((l2 < lmin2 && !(fixed[f1] && fixed[f2])) || l2 > lmax2) return true;
    // angle opposite each edge: cos = (p² + q² − r²) / (2 p q)
    for (const [r, p, q] of [[ab, bc, ca], [bc, ca, ab], [ca, ab, bc]])
      if ((p + q - r) / (2 * Math.sqrt(p * q)) > cmax) return true;
  }
  return false;
}

// m: { x, y, u, v, [us, vs], fixed, tri, fields: { name: Float64Array per triangle } }
// conserved: names of fields whose totals (value × area) must be conserved
// Returns a new mesh of the same shape plus stats { collapses, splits, flips }.
export function remesh(m, h, opts = {}, conserved = ['c', 'h']) {
  const o = { ...REMESH_DEFAULTS, ...opts };
  const lmin = o.minEdge * h, lmax = o.maxEdge * h, minArea = 1e-4 * h * h;
  const X = Array.from(m.x), Y = Array.from(m.y);
  // node vectors carried along: velocity u, v, and the solver's own velocity
  // us, vs if given (see model/model.js); new nodes get the mean of their edge
  const nodeKeys = ['u', 'v', 'us', 'vs'].filter(k => m[k]);
  const NV = nodeKeys.map(k => Array.from(m[k]));
  const F = Array.from(m.fixed);
  const names = Object.keys(m.fields);
  const cons = names.map(n => conserved.includes(n));
  const T = [];                                     // { v: [a, b, c], f: [...], alive }
  const ne0 = m.tri.length / 3, n0 = X.length;
  for (let e = 0; e < ne0; e++) T.push({ v: [m.tri[3 * e], m.tri[3 * e + 1], m.tri[3 * e + 2]],
    f: names.map(n => m.fields[n][e]), alive: true });
  // star of a node = set of its alive triangles. Building a Set for every node
  // is slow on a large mesh, and only a few nodes are touched, so the input
  // mesh's stars are kept in compact arrays (first, list) and a node's Set is
  // made on first use by S(n).
  const first = new Int32Array(n0 + 1), list = new Int32Array(3 * ne0);
  for (let k = 0; k < 3 * ne0; k++) first[m.tri[k] + 1]++;
  for (let i = 0; i < n0; i++) first[i + 1] += first[i];
  const fill = first.slice(0, n0);
  for (let k = 0; k < 3 * ne0; k++) list[fill[m.tri[k]]++] = (k / 3) | 0;
  const star = new Array(n0);                       // Set, or undefined if not touched yet
  const S = n => star[n] ?? (star[n] = new Set(list.subarray(first[n], first[n + 1])));
  const degree = n => (star[n] ? star[n].size : first[n + 1] - first[n]);
  const stats = { collapses: 0, splits: 0, flips: 0, trims: 0 };

  function addTri(v, f) {
    const t = T.length;
    T.push({ v, f, alive: true });
    for (const n of v) S(n).add(t);
    return t;
  }
  const area = ([a, b, c]) => ((X[b] - X[a]) * (Y[c] - Y[a]) - (X[c] - X[a]) * (Y[b] - Y[a])) / 2;
  const len = (a, b) => { const dx = X[b] - X[a], dy = Y[b] - Y[a]; return Math.sqrt(dx * dx + dy * dy); };
  const edgeTris = (a, b) => [...S(a)].filter(t => S(b).has(t));
  const neighbours = n => { const s = new Set(); for (const t of S(n)) for (const k of T[t].v) if (k !== n) s.add(k); return s; };
  const onBoundary = n => [...neighbours(n)].some(k => edgeTris(n, k).length === 1);
  const minAngle = v => {
    const [a, b, c] = v, A = len(b, c), B = len(c, a), C = len(a, b);
    const ang = (p, q, r) => Math.acos(Math.max(-1, Math.min(1, (q * q + r * r - p * p) / (2 * q * r))));
    return Math.min(ang(A, B, C), ang(B, C, A), ang(C, A, B)) * RAD;
  };
  // fast test: has the triangle an angle below `deg`, i.e. a cosine above
  // cos(deg)? A triangle with a zero-length edge counts as yes.
  const angleBelow = (v, cosMax) => {
    const [a, b, c] = v;
    const ab = (X[b] - X[a]) ** 2 + (Y[b] - Y[a]) ** 2;
    const bc = (X[c] - X[b]) ** 2 + (Y[c] - Y[b]) ** 2;
    const ca = (X[a] - X[c]) ** 2 + (Y[a] - Y[c]) ** 2;
    // angle opposite r between sides p, q: cos = (p² + q² − r²) / (2 p q), squared lengths here
    const test = (r, p, q) => { const d = 2 * Math.sqrt(p * q); return !(d > 0) || p + q - r > cosMax * d; };
    return test(ab, bc, ca) || test(bc, ca, ab) || test(ca, ab, bc);
  };
  const cosSliver = Math.cos(o.sliverAngle / RAD), cosFlat = Math.cos(o.sliverAngle / 2 / RAD);
  const cosMin = Math.cos(o.minAngle / RAD);

  // replace triangles `old` (indices) by triangles with vertex lists `nv`;
  // returns false (and changes nothing) if the ice could not be conserved
  function replace(old, nv) {
    if (!nv.length) return false;
    const oldPoly = old.map(t => T[t].v.map(n => [X[n], Y[n]]));
    const oldArea = oldPoly.map(polyArea);
    const newPoly = nv.map(v => v.map(n => [X[n], Y[n]]));
    const newArea = newPoly.map(polyArea);
    const nf = nv.map(() => names.map(() => 0)), cover = nv.map(() => 0);
    newPoly.forEach((P, i) => {
      old.forEach((t, j) => {
        const w = polyArea(clip(oldPoly[j], P));
        if (w <= 0) return;
        cover[i] += w;
        T[t].f.forEach((val, k) => { nf[i][k] += val * w; });
      });
    });
    nf.forEach((f, i) => f.forEach((s, k) => {
      f[k] = cons[k] ? s / newArea[i] : (cover[i] > 0 ? s / cover[i] : 0);
    }));
    // exact conservation over the cavity
    const scale = names.map((_, k) => {
      if (!cons[k]) return 1;
      let before = 0, after = 0;
      old.forEach((t, j) => { before += T[t].f[k] * oldArea[j]; });
      nf.forEach((f, i) => { after += f[k] * newArea[i]; });
      return after > 0 ? before / after : (before > 0 ? NaN : 1);
    });
    if (scale.some(Number.isNaN)) return false;
    nf.forEach(f => scale.forEach((r, k) => { f[k] *= r; }));
    for (const t of old) { T[t].alive = false; for (const n of T[t].v) S(n).delete(t); }
    nv.forEach((v, i) => addTri(v, nf[i]));
    return true;
  }

  // b disappears into a (a keeps its position and velocity)
  function collapse(a, b) {
    if (F[b] || !degree(a) || !degree(b)) return false;
    const shared = edgeTris(a, b);
    if (!shared.length) return false;
    // link condition: a and b share only the opposite corners of their common triangles
    const opp = new Set(shared.map(t => T[t].v.find(n => n !== a && n !== b)));
    const na = neighbours(a);
    for (const k of neighbours(b)) if (k !== a && na.has(k) && !opp.has(k)) return false;
    const cavity = [...S(b)];
    const nv = cavity.filter(t => !shared.includes(t)).map(t => T[t].v.map(n => (n === b ? a : n)));
    if (nv.some(v => area(v) < minArea)) return false;
    // moving an outline node changes the mesh footprint: allow only a small change
    if (onBoundary(b)) {
      const before = cavity.reduce((s, t) => s + area(T[t].v), 0), after = nv.reduce((s, v) => s + area(v), 0);
      if (Math.abs(after - before) > 0.05 * before) return false;
    }
    if (!replace(cavity, nv)) return false;
    stats.collapses++;
    return true;
  }

  function split(a, b) {
    const shared = edgeTris(a, b);
    if (!shared.length) return false;
    const m = X.length;
    X.push((X[a] + X[b]) / 2); Y.push((Y[a] + Y[b]) / 2);
    for (const W of NV) W.push((W[a] + W[b]) / 2);
    F.push(shared.length === 1 && F[a] && F[b] ? 1 : 0);   // a new node on the coast stays fixed
    star.push(new Set());
    const nv = [];
    for (const t of shared) {
      const v = T[t].v, i = v.findIndex((n, k) => (n === a && v[(k + 1) % 3] === b) || (n === b && v[(k + 1) % 3] === a));
      const [p, q, r] = [v[i], v[(i + 1) % 3], v[(i + 2) % 3]];
      nv.push([p, m, r], [m, q, r]);
    }
    if (!replace(shared, nv)) { X.pop(); Y.pop(); for (const W of NV) W.pop(); F.pop(); star.pop(); return false; }
    stats.splits++;
    return true;
  }

  function flip(a, b) {
    const shared = edgeTris(a, b);
    if (shared.length !== 2) return false;
    const [t1, t2] = shared.map(t => T[t].v);
    // orient: t1 contains a -> b, t2 contains b -> a
    const i1 = t1.findIndex((n, k) => n === a && t1[(k + 1) % 3] === b);
    const [P, Q] = i1 >= 0 ? [t1, t2] : [t2, t1];
    const c = P.find(n => n !== a && n !== b), d = Q.find(n => n !== a && n !== b);
    if (c === d || degree(c) === 0 || neighbours(c).has(d)) return false;
    const nv = [[a, d, c], [d, b, c]];
    if (nv.some(v => area(v) < minArea)) return false;
    const before = Math.min(minAngle(P), minAngle(Q)), after = Math.min(minAngle(nv[0]), minAngle(nv[1]));
    if (after <= before + 0.5) return false;
    if (!replace(shared, nv)) return false;
    stats.flips++;
    return true;
  }

  // would removing triangle t split the triangles around node w into two fans
  // that touch only at w?
  function pinches(w, t) {
    const fan = [...S(w)].filter(k => k !== t);
    if (!fan.length) return false;
    const seen = new Set([fan[0]]), stack = [fan[0]];
    while (stack.length) {
      const k = stack.pop();
      for (const n of T[k].v) {
        if (n === w) continue;
        for (const j of edgeTris(w, n)) if (j !== t && !seen.has(j)) { seen.add(j); stack.push(j); }
      }
    }
    return seen.size < fan.length;
  }

  // remove sliver t if it has an edge on the outline; its conserved amounts go
  // to the triangles across its other edges. Not if that would pinch the mesh
  // (leave two groups of triangles touching at a single node), unless the node
  // is on land or the sliver holds no ice.
  function trim(t) {
    const v = T[t].v;
    const outer = [0, 1, 2].filter(k => edgeTris(v[k], v[(k + 1) % 3]).length === 1);
    if (!outer.length) return false;
    // a pinch is harmless at a land node (a wall) or where the sliver holds no ice
    const w = v[(outer[0] + 2) % 3];
    const empty = names.every((_, f) => !cons[f] || T[t].f[f] === 0);
    if (outer.length === 1 && !F[w] && !empty && pinches(w, t)) return false;
    let nbrs = [0, 1, 2].filter(k => !outer.includes(k))
      .flatMap(k => edgeTris(v[k], v[(k + 1) % 3]).filter(n => n !== t));
    // a detached sliver (no edge shared) gives its ice to the triangles at its corners
    if (!nbrs.length) nbrs = [...new Set(v.flatMap(n => [...S(n)]))].filter(n => n !== t);
    // a sliver with no neighbours at all can only go if it carries nothing that must be conserved
    if (!nbrs.length && names.some((_, f) => cons[f] && T[t].f[f] !== 0)) return false;
    const A = area(v), nA = nbrs.map(n => area(T[n].v)), total = nA.reduce((p, q) => p + q, 0);
    names.forEach((_, f) => {
      if (!cons[f] || !nbrs.length) return;
      const amount = T[t].f[f] * A;
      nbrs.forEach((n, i) => { T[n].f[f] += amount * (nA[i] / total) / nA[i]; });
    });
    T[t].alive = false;
    for (const n of v) S(n).delete(t);
    stats.trims++;
    return true;
  }

  // unique edges [a, b, length] whose length passes `keep`. Each interior edge
  // is seen from both its triangles; the length test comes first so that only
  // the few candidate edges are deduplicated, by a numeric key a × N + b.
  const edges = keep => {
    const N = X.length, seen = new Set(), list = [];
    for (const t of T) {
      if (!t.alive) continue;
      for (let k = 0; k < 3; k++) {
        const a = t.v[k], b = t.v[(k + 1) % 3], l = len(a, b);
        if (!keep(l)) continue;
        const id = a < b ? a * N + b : b * N + a;
        if (!seen.has(id)) { seen.add(id); list.push([a, b, l]); }
      }
    }
    return list;
  };

  // 1. collapse short edges (shortest first) and the shortest edge of each sliver
  const short = edges(l => l < lmin);
  for (const t of T) {
    if (!t.alive || !angleBelow(t.v, cosSliver)) continue;
    const [a, b, c] = t.v;
    short.push([[a, b, len(a, b)], [b, c, len(b, c)], [c, a, len(c, a)]].sort((p, q) => p[2] - q[2])[0]);
  }
  for (const [a, b, l0] of short.sort((p, q) => p[2] - q[2])) {
    if (!degree(a) || !degree(b) || !edgeTris(a, b).length || len(a, b) > l0) continue;
    // [keep, drop]: prefer keeping fixed and outline nodes, dropping interior ones
    const score = ([k, d]) => (F[k] ? 4 : 0) + (onBoundary(k) ? 2 : 0) - (onBoundary(d) ? 1 : 0);
    const options = [[a, b], [b, a]].filter(([, d]) => !F[d]).sort((p, q) => score(q) - score(p));
    for (const [keep, drop] of options) if (collapse(keep, drop)) break;
  }
  // 1b. trim flat slivers left on the outline
  for (let t = 0; t < T.length; t++) if (T[t].alive && angleBelow(T[t].v, cosFlat)) trim(t);
  // 2. split long edges, longest first
  for (const [a, b] of edges(l => l > lmax).sort((p, q) => q[2] - p[2]))
    if (degree(a) && degree(b) && len(a, b) > lmax) split(a, b);
  // 3. flip edges of poorly shaped triangles
  for (let sweep = 0; sweep < 4; sweep++) {
    let n = 0;
    for (let t = 0; t < T.length; t++) {
      if (!T[t].alive || !angleBelow(T[t].v, cosMin)) continue;
      const v = T[t].v;
      for (let k = 0; k < 3 && T[t].alive; k++) if (flip(v[k], v[(k + 1) % 3])) n++;
    }
    if (!n) break;
  }

  // compact
  const map = new Int32Array(X.length).fill(-1);
  let nn = 0;
  for (let i = 0; i < X.length; i++) if (degree(i)) map[i] = nn++;
  const alive = T.filter(t => t.alive);
  const out = {
    x: new Float64Array(nn), y: new Float64Array(nn),
    fixed: new Uint8Array(nn), tri: new Uint32Array(3 * alive.length), fields: {}, stats,
  };
  for (const k of nodeKeys) out[k] = new Float64Array(nn);
  for (let i = 0; i < X.length; i++) if (map[i] >= 0) {
    const j = map[i];
    out.x[j] = X[i]; out.y[j] = Y[i]; out.fixed[j] = F[i];
    nodeKeys.forEach((k, q) => { out[k][j] = NV[q][i]; });
  }
  alive.forEach((t, e) => { for (let k = 0; k < 3; k++) out.tri[3 * e + k] = map[t.v[k]]; });
  names.forEach((n, k) => {
    const arr = m.fields[n];
    out.fields[n] = new arr.constructor(alive.length);
    alive.forEach((t, e) => { out.fields[n][e] = t.f[k]; });
  });
  return out;
}

// --- geometry helpers ------------------------------------------------------

function polyArea(P) {
  let s = 0;
  for (let i = 0; i < P.length; i++) {
    const p = P[i], q = P[(i + 1) % P.length];
    s += p[0] * q[1] - q[0] * p[1];
  }
  return Math.max(0, s / 2);
}

// Sutherland–Hodgman: part of polygon S inside convex counter-clockwise polygon C
function clip(S, C) {
  let out = S;
  for (let i = 0; i < C.length && out.length; i++) {
    const a = C[i], b = C[(i + 1) % C.length];
    const side = p => (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
    const inp = out;
    out = [];
    for (let j = 0; j < inp.length; j++) {
      const p = inp[j], q = inp[(j + 1) % inp.length];
      const sp = side(p), sq = side(q);
      if (sp >= 0) out.push(p);
      if ((sp >= 0) !== (sq >= 0)) {
        const t = sp / (sp - sq);
        out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
      }
    }
  }
  return out;
}
