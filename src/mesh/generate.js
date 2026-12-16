// Initial triangular mesh of the model domain.
//
//   1. Boundary: each domain ring is resampled to nodes about `h` apart. Runs of
//      closed (land) or open (water) boundary keep their type; runs shorter than
//      h/2 join their neighbour; islands with perimeter < 2.5 h are dropped.
//   2. Interior: Poisson-disk points (no two closer than ~0.76 h, giving mean edges ≈ h), so the mesh
//      has no preferred directions (important for brittle rheologies).
//   3. Delaunay triangulation; triangles outside the domain are removed;
//      edges longer than 1.6 h get a node at their midpoint (narrow passages).
//   4. A few rounds of Laplacian smoothing of interior nodes + re-triangulation.
//
// Output mesh (all positions in metres, projection x/y):
//   x, y       Float64Array  node positions
//   bnd        Uint8Array    node type: 0 interior, 1 closed boundary, 2 open boundary
//   tri        Uint32Array   3 node indices per triangle, counter-clockwise
//   edges      Uint32Array   boundary edges as node pairs [a0, b0, a1, b1, ...]
//   edgeType   Uint8Array    1 closed, 2 open, per boundary edge
//   rings      resampled domain outline; inside(x, y) point-in-domain test

import Delaunator from '../vendor/delaunator.js';

export const CLOSED = 1, OPEN = 2;
const TYPE = { closed: CLOSED, open: OPEN };

export function generateMesh(domain, { h = 50e3, seed = 1, smoothing = 3 } = {}) {
  const rings = resampleRings(domain.rings, h);
  const inside = makeInsideTest(rings, h / 4);
  const rand = mulberry32(seed);

  // boundary nodes
  const px = [], py = [], bnd = [];
  const ringStart = [];
  for (const r of rings) {
    ringStart.push(px.length);
    for (const [x, y] of r.pts) { px.push(x); py.push(y); bnd.push(0); }
  }
  // boundary node type: closed wins (a node touching land is held by land)
  rings.forEach((r, k) => {
    const n = r.pts.length, s = ringStart[k];
    for (let i = 0; i < n; i++) {
      const t = TYPE[r.type[i]];
      for (const node of [s + i, s + (i + 1) % n])
        bnd[node] = bnd[node] === CLOSED ? CLOSED : t;
    }
  });
  const nb = px.length;

  // interior nodes
  const pts = poissonDisk(rings, inside, h * 0.76, rand, px, py);
  for (const [x, y] of pts) { px.push(x); py.push(y); bnd.push(0); }

  // split over-long edges (narrow passages where Poisson points do not fit)
  let tri = triangulate(px, py, inside, h);
  for (let it = 0; it < 4; it++) {
    const added = refine(px, py, tri, inside, h);
    if (!added) break;
    for (let k = 0; k < added; k++) bnd.push(0);
    tri = triangulate(px, py, inside, h);
  }

  const x = Float64Array.from(px), y = Float64Array.from(py);
  for (let it = 0; it < smoothing; it++) {
    smooth(x, y, nb, tri, inside);
    tri = triangulate(x, y, inside, h);
  }

  // drop nodes that ended up in no triangle
  const used = new Uint8Array(x.length);
  for (const v of tri) used[v] = 1;
  const remap = new Int32Array(x.length).fill(-1);
  let m = 0;
  for (let i = 0; i < x.length; i++) if (used[i]) remap[i] = m++;
  const mesh = {
    x: new Float64Array(m), y: new Float64Array(m), bnd: new Uint8Array(m),
    tri: tri.map(v => remap[v]),
  };
  for (let i = 0; i < x.length; i++) if (used[i]) {
    const j = remap[i];
    mesh.x[j] = x[i]; mesh.y[j] = y[i]; mesh.bnd[j] = bnd[i];
  }
  Object.assign(mesh, boundaryEdges(mesh));
  mesh.stats = meshStats(mesh, rings, domain.rings.length);
  mesh.h = h;
  mesh.rings = rings;     // resampled outline the mesh was built from
  mesh.inside = inside;   // (x, y) -> is the point inside the domain?
  return mesh;
}

// ---------------------------------------------------------------------------
// 1. boundary

function resampleRings(rings, h) {
  const out = [];
  for (const r of rings) {
    const n = r.pts.length;
    const seg = r.pts.map((p, i) => {
      const q = r.pts[(i + 1) % n];
      return Math.hypot(q[0] - p[0], q[1] - p[1]);
    });
    const perimeter = seg.reduce((s, l) => s + l, 0);
    const signedArea = r.pts.reduce((s, p, i) => {
      const q = r.pts[(i + 1) % n];
      return s + (p[0] * q[1] - q[0] * p[1]) / 2;
    }, 0);
    if (signedArea < 0 && perimeter < 2.5 * h) continue; // tiny island

    // runs of equal type: start vertex s (taken modulo n), c segments, length, type
    let runs = [];
    const start = r.type.findIndex((t, i) => t !== r.type[(i - 1 + n) % n]);
    // sharp outline (idealised setups): every vertex is a corner to keep
    if (r.sharp) runs = r.pts.map((_, i) => ({ s: i, c: 1, len: seg[i], type: r.type[i] }));
    else if (start < 0) runs.push({ s: 0, c: n, len: perimeter, type: r.type[0] });
    else {
      for (let k = 0; k < n; k++) {
        const i = (start + k) % n;
        const last = runs[runs.length - 1];
        if (last && last.type === r.type[i]) { last.c++; last.len += seg[i]; }
        else runs.push({ s: start + k, c: 1, len: seg[i], type: r.type[i] });
      }
      // runs shorter than h/2 take the type of the previous run; merge equal neighbours
      for (let changed = true; changed && runs.length > 1;) {
        changed = false;
        runs.forEach((run, k) => {
          const prev = runs[(k - 1 + runs.length) % runs.length];
          if (run.len < h / 2 && prev.type !== run.type) { run.type = prev.type; changed = true; }
        });
        const merged = [];
        for (const run of runs) {
          const last = merged[merged.length - 1];
          if (last && last.type === run.type) { last.c += run.c; last.len += run.len; }
          else merged.push({ ...run });
        }
        if (merged.length > 1 && merged[0].type === merged[merged.length - 1].type) {
          const last = merged.pop();
          merged[0] = { s: last.s, c: last.c + merged[0].c, len: last.len + merged[0].len, type: last.type };
        }
        runs = merged;
      }
    }

    // place nodes along each run by arc length
    const pts = [], type = [];
    const at = (vertex, frac) => {
      const i = vertex % n, p = r.pts[i], q = r.pts[(i + 1) % n];
      return [p[0] + frac * (q[0] - p[0]), p[1] + frac * (q[1] - p[1])];
    };
    for (const run of runs) {
      const k = Math.max(1, Math.round(run.len / h));
      const step = run.len / k;
      let v = run.s, acc = 0; // distance at start of vertex v
      for (let q = 0; q < k; q++) {
        const target = q * step;
        while (acc + seg[v % n] < target - 1e-6) { acc += seg[v % n]; v++; }
        pts.push(at(v, seg[v % n] ? (target - acc) / seg[v % n] : 0));
        type.push(run.type);
      }
    }
    if (pts.length >= 3) out.push({ pts, type, hole: signedArea < 0 });
  }
  return out;
}

// Point-in-domain test (even-odd over all rings).
// A raster with cells of size `cs` is classified once: cells that the outline
// does not touch are wholly inside or outside and answer at once; only cells
// near the outline use the exact polygon test.
export function makeInsideTest(rings, cs) {
  const exact = makeExactTest(rings);
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (const r of rings) for (const [x, y] of r.pts) {
    x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y);
  }
  const nx = Math.ceil((x1 - x0) / cs) + 1, ny = Math.ceil((y1 - y0) / cs) + 1;
  const MIXED = 2;
  const cell = new Uint8Array(nx * ny);
  for (const r of rings)
    r.pts.forEach((p, k) => {
      const q = r.pts[(k + 1) % r.pts.length];
      const i0 = Math.floor((Math.min(p[0], q[0]) - x0) / cs), i1 = Math.floor((Math.max(p[0], q[0]) - x0) / cs);
      const j0 = Math.floor((Math.min(p[1], q[1]) - y0) / cs), j1 = Math.floor((Math.max(p[1], q[1]) - y0) / cs);
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) cell[j * nx + i] = MIXED;
    });
  for (let j = 0; j < ny; j++)
    for (let i = 0; i < nx; i++)
      if (cell[j * nx + i] !== MIXED) cell[j * nx + i] = exact(x0 + (i + 0.5) * cs, y0 + (j + 0.5) * cs) ? 1 : 0;
  return (x, y) => {
    const i = Math.floor((x - x0) / cs), j = Math.floor((y - y0) / cs);
    if (i < 0 || j < 0 || i >= nx || j >= ny) return false;
    const v = cell[j * nx + i];
    return v === MIXED ? exact(x, y) : v === 1;
  };
}

// exact even-odd test, edges binned in y strips
function makeExactTest(rings) {
  const edges = [];
  for (const r of rings)
    r.pts.forEach((p, i) => edges.push([p, r.pts[(i + 1) % r.pts.length]]));
  let y0 = Infinity, y1 = -Infinity;
  for (const [p] of edges) { y0 = Math.min(y0, p[1]); y1 = Math.max(y1, p[1]); }
  const nbin = Math.max(1, Math.ceil(edges.length / 4));
  const bh = (y1 - y0) / nbin || 1;
  const bins = Array.from({ length: nbin }, () => []);
  for (const e of edges) {
    const a = Math.floor((Math.min(e[0][1], e[1][1]) - y0) / bh);
    const b = Math.floor((Math.max(e[0][1], e[1][1]) - y0) / bh);
    for (let k = Math.max(0, a); k <= Math.min(nbin - 1, b); k++) bins[k].push(e);
  }
  return (x, y) => {
    if (y < y0 || y > y1) return false;
    const bin = bins[Math.min(nbin - 1, Math.floor((y - y0) / bh))];
    let c = false;
    for (const [p, q] of bin)
      if ((p[1] > y) !== (q[1] > y) && x < p[0] + (y - p[1]) * (q[0] - p[0]) / (q[1] - p[1])) c = !c;
    return c;
  };
}

// ---------------------------------------------------------------------------
// 2. interior points (Bridson's Poisson-disk sampling), avoiding boundary nodes

function poissonDisk(rings, inside, r, rand, bx, by) {
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (const ring of rings) for (const [x, y] of ring.pts) {
    x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y);
  }
  const cs = r / Math.SQRT2;
  const gw = Math.ceil((x1 - x0) / cs) + 1, gh = Math.ceil((y1 - y0) / cs) + 1;
  const cell = new Int32Array(gw * gh).fill(-1);
  const P = [];
  const key = (x, y) => Math.floor((y - y0) / cs) * gw + Math.floor((x - x0) / cs);
  const bcell = new Map(); // boundary nodes, several per cell possible
  for (let i = 0; i < bx.length; i++) {
    const k = key(bx[i], by[i]);
    if (!bcell.has(k)) bcell.set(k, []);
    bcell.get(k).push(i);
  }
  const ok = (x, y) => {
    if (x < x0 || x > x1 || y < y0 || y > y1 || !inside(x, y)) return false;
    const ci = Math.floor((x - x0) / cs), cj = Math.floor((y - y0) / cs);
    for (let dj = -2; dj <= 2; dj++)
      for (let di = -2; di <= 2; di++) {
        const a = ci + di, b = cj + dj;
        if (a < 0 || b < 0 || a >= gw || b >= gh) continue;
        const p = cell[b * gw + a];
        if (p >= 0 && (P[p][0] - x) ** 2 + (P[p][1] - y) ** 2 < r * r) return false;
        for (const i of bcell.get(b * gw + a) ?? [])
          if ((bx[i] - x) ** 2 + (by[i] - y) ** 2 < 0.7 * 0.7 * r * r) return false;
      }
    return true;
  };
  const add = (x, y) => { cell[key(x, y)] = P.length; P.push([x, y]); return P.length - 1; };

  // seeds: try a coarse lattice so every disconnected part gets points
  const active = [];
  for (let y = y0 + r / 2; y < y1; y += 3 * r)
    for (let x = x0 + r / 2; x < x1; x += 3 * r)
      if (ok(x, y)) active.push(add(x, y));
  while (active.length) {
    const ai = Math.floor(rand() * active.length);
    const [ax, ay] = P[active[ai]];
    let found = false;
    for (let t = 0; t < 30; t++) {
      const ang = 2 * Math.PI * rand(), rad = r * (1 + rand());
      const x = ax + rad * Math.cos(ang), y = ay + rad * Math.sin(ang);
      if (ok(x, y)) { active.push(add(x, y)); found = true; break; }
    }
    if (!found) { active[ai] = active[active.length - 1]; active.pop(); }
  }
  return P;
}

// ---------------------------------------------------------------------------
// 3. triangulation, keeping triangles inside the domain

function triangulate(x, y, inside, h) {
  const coords = new Float64Array(2 * x.length);
  for (let i = 0; i < x.length; i++) { coords[2 * i] = x[i]; coords[2 * i + 1] = y[i]; }
  const t = new Delaunator(coords).triangles;
  const keep = [];
  for (let k = 0; k < t.length; k += 3) {
    let a = t[k], b = t[k + 1], c = t[k + 2];
    const area = ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2;
    if (Math.abs(area) < 0.01 * h * h) continue; // slivers along straight boundaries
    if (area < 0) [b, c] = [c, b]; // store counter-clockwise
    // centroid and edge midpoints must be inside (rejects triangles bridging land)
    const pts = [[(x[a] + x[b] + x[c]) / 3, (y[a] + y[b] + y[c]) / 3],
      [(x[a] + x[b]) / 2, (y[a] + y[b]) / 2], [(x[b] + x[c]) / 2, (y[b] + y[c]) / 2],
      [(x[c] + x[a]) / 2, (y[c] + y[a]) / 2]];
    if (pts.every(([px, py]) => insideOrOn(inside, px, py, h))) keep.push(a, b, c);
  }
  return Uint32Array.from(keep);
}

// add a node at the midpoint of each interior edge longer than 1.6 h
function refine(px, py, tri, inside, h) {
  const seen = new Set();
  let added = 0;
  for (let k = 0; k < tri.length; k += 3)
    for (let e = 0; e < 3; e++) {
      const a = tri[k + e], b = tri[k + (e + 1) % 3];
      const key = a < b ? `${a},${b}` : `${b},${a}`;
      if (seen.has(key)) continue;
      seen.add(key);
      if (Math.hypot(px[b] - px[a], py[b] - py[a]) < 1.6 * h) continue;
      const mx = (px[a] + px[b]) / 2, my = (py[a] + py[b]) / 2;
      if (!inside(mx, my)) continue; // boundary edge: leave it
      px.push(mx); py.push(my); added++;
    }
  return added;
}

// midpoints of boundary edges lie exactly on the outline: nudge test points
function insideOrOn(inside, x, y, h) {
  if (inside(x, y)) return true;
  const d = 1e-3 * h;
  return inside(x + d, y) || inside(x - d, y) || inside(x, y + d) || inside(x, y - d);
}

// ---------------------------------------------------------------------------
// 4. Laplacian smoothing of interior nodes

function smooth(x, y, nb, tri, inside) {
  const n = x.length;
  const sx = new Float64Array(n), sy = new Float64Array(n), cnt = new Uint32Array(n);
  for (let k = 0; k < tri.length; k += 3)
    for (let e = 0; e < 3; e++) {
      const a = tri[k + e], b = tri[k + (e + 1) % 3];
      sx[a] += x[b]; sy[a] += y[b]; cnt[a]++;
      sx[b] += x[a]; sy[b] += y[a]; cnt[b]++;
    }
  for (let i = nb; i < n; i++) {
    if (!cnt[i]) continue;
    const nx = sx[i] / cnt[i], ny = sy[i] / cnt[i];
    if (inside(nx, ny)) { x[i] = nx; y[i] = ny; }
  }
}

// ---------------------------------------------------------------------------
// mesh boundary and quality

function boundaryEdges(mesh) {
  const { tri, bnd } = mesh;
  const count = new Map();
  const key = (a, b) => (a < b ? a * 4294967296 + b : b * 4294967296 + a);
  for (let k = 0; k < tri.length; k += 3)
    for (let e = 0; e < 3; e++) {
      const a = tri[k + e], b = tri[k + (e + 1) % 3];
      const kk = key(a, b);
      const c = count.get(kk);
      count.set(kk, c ? [c[0] + 1, a, b] : [1, a, b]);
    }
  const edges = [], edgeType = [];
  for (const [c, a, b] of count.values()) {
    if (c !== 1) continue;
    edges.push(a, b);
    // open only if both ends are on open boundary; anything touching land is closed
    edgeType.push(bnd[a] === OPEN && bnd[b] === OPEN ? OPEN : CLOSED);
  }
  return { edges: Uint32Array.from(edges), edgeType: Uint8Array.from(edgeType) };
}

export function meshStats(mesh, rings = [], ringsIn = 0) {
  const { x, y, tri, edges, edgeType } = mesh;
  let lmin = Infinity, lmax = 0, lsum = 0, nl = 0, amin = 180, below30 = 0, area = 0;
  for (let k = 0; k < tri.length; k += 3) {
    const v = [tri[k], tri[k + 1], tri[k + 2]];
    const L = v.map((a, e) => { const b = v[(e + 1) % 3]; return Math.hypot(x[b] - x[a], y[b] - y[a]); });
    for (const l of L) { lmin = Math.min(lmin, l); lmax = Math.max(lmax, l); lsum += l; nl++; }
    for (let e = 0; e < 3; e++) {
      const a = L[e], b = L[(e + 1) % 3], c = L[(e + 2) % 3]; // angle opposite c
      const ang = Math.acos(Math.max(-1, Math.min(1, (a * a + b * b - c * c) / (2 * a * b)))) * 180 / Math.PI;
      amin = Math.min(amin, ang);
      if (ang < 30) below30++;
    }
    area += ((x[v[1]] - x[v[0]]) * (y[v[2]] - y[v[0]]) - (x[v[2]] - x[v[0]]) * (y[v[1]] - y[v[0]])) / 2;
  }
  let closed = 0, open = 0;
  for (let k = 0; k < edgeType.length; k++) {
    const a = edges[2 * k], b = edges[2 * k + 1];
    const l = Math.hypot(x[b] - x[a], y[b] - y[a]);
    if (edgeType[k] === CLOSED) closed += l; else open += l;
  }
  return {
    nodes: x.length, triangles: tri.length / 3,
    edgeMinKm: lmin / 1e3, edgeMeanKm: lsum / nl / 1e3, edgeMaxKm: lmax / 1e3,
    minAngle: amin, below30Pct: 100 * below30 / tri.length,
    areaKm2: area / 1e6, closedKm: closed / 1e3, openKm: open / 1e3,
    islandsDropped: ringsIn - rings.length,
  };
}

function mulberry32(a) {
  return () => {
    a |= 0; a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
