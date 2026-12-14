// Model domain from a sea-ice concentration grid.
//
// A water cell belongs to the domain if
//   * it is within `marginKm` of a cell with SIC > `minSIC` %, and
//   * its latitude is at least `minLat`,
// and it is part of the largest connected (4-neighbour) region of such cells.
//
// The domain outline is traced through cell centres (marching squares), so it
// runs halfway between domain cells and outside cells. Each boundary segment is
//   closed — the outside next to it is land: ice cannot pass and piles up;
//   open   — the outside is water: ice leaves the domain and is removed.

import { LAND, toLatLon } from './grid.js';

export const DEFAULTS = { minSIC: 0, marginKm: 100, minLat: 65 };

export function buildDomain(grid, opts = {}) {
  const { minSIC, marginKm, minLat } = { ...DEFAULTS, ...opts };
  const { nx, ny, dx, sic } = grid;
  const n = nx * ny;
  const land = new Uint8Array(n);
  for (let k = 0; k < n; k++) land[k] = sic[k] === LAND;

  // 1. water within the margin of ice (disk dilation)
  const r = marginKm * 1000 / dx;
  const ri = Math.floor(r);
  const disk = [];
  for (let dj = -ri; dj <= ri; dj++)
    for (let di = -ri; di <= ri; di++)
      if (di * di + dj * dj <= r * r + 1e-9) disk.push([di, dj]);

  const near = new Uint8Array(n);
  for (let j = 0; j < ny; j++)
    for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      if (land[k] || sic[k] <= minSIC) continue;
      for (const [di, dj] of disk) {
        const a = i + di, b = j + dj;
        if (a >= 0 && a < nx && b >= 0 && b < ny) near[b * nx + a] = 1;
      }
    }

  // 2. candidate cells: water, near ice, far enough north
  const cand = new Uint8Array(n);
  for (let j = 0; j < ny; j++)
    for (let i = 0; i < nx; i++) {
      const k = j * nx + i;
      if (!land[k] && near[k] && toLatLon(grid.x(i), grid.y(j))[0] >= minLat) cand[k] = 1;
    }

  // 3. keep the largest connected region (drops e.g. the Gulf of Bothnia)
  const mask = largestComponent(cand, nx, ny);

  // 4. trace the outline and classify its segments
  const at = (i, j) => (i >= 0 && i < nx && j >= 0 && j < ny ? j * nx + i : -1);
  const isLand = (i, j) => { const k = at(i, j); return k >= 0 && land[k] === 1; };
  const rings = contour(mask, nx, ny, grid, outside =>
    outside.some(([i, j]) => isLand(i, j)) ? 'closed' : 'open');

  let cells = 0, iceCells = 0;
  for (let k = 0; k < n; k++) if (mask[k]) { cells++; if (sic[k] > minSIC) iceCells++; }
  const len = { closed: 0, open: 0 };
  for (const ring of rings)
    ring.pts.forEach((p, s) => {
      const q = ring.pts[(s + 1) % ring.pts.length];
      len[ring.type[s]] += Math.hypot(q[0] - p[0], q[1] - p[1]);
    });

  return {
    opts: { minSIC, marginKm, minLat }, mask, land, rings,
    stats: {
      areaKm2: cells * dx * dx / 1e6,
      iceAreaKm2: iceCells * dx * dx / 1e6,
      closedKm: len.closed / 1000,
      openKm: len.open / 1000,
      rings: rings.length,
    },
  };
}

function largestComponent(cand, nx, ny) {
  const label = new Int32Array(nx * ny).fill(-1);
  const sizes = [];
  const stack = [];
  for (let s = 0; s < nx * ny; s++) {
    if (!cand[s] || label[s] >= 0) continue;
    const id = sizes.length;
    let size = 0;
    label[s] = id; stack.push(s);
    while (stack.length) {
      const k = stack.pop(); size++;
      const i = k % nx, j = (k - i) / nx;
      for (const [a, b] of [[i + 1, j], [i - 1, j], [i, j + 1], [i, j - 1]]) {
        if (a < 0 || a >= nx || b < 0 || b >= ny) continue;
        const m = b * nx + a;
        if (cand[m] && label[m] < 0) { label[m] = id; stack.push(m); }
      }
    }
    sizes.push(size);
  }
  const best = sizes.indexOf(Math.max(...sizes));
  const mask = new Uint8Array(nx * ny);
  for (let k = 0; k < nx * ny; k++) mask[k] = label[k] === best && best >= 0;
  return mask;
}

// Marching squares over cell centres. Returns closed rings in model x, y (m),
// oriented with the domain on the left: outer rings counter-clockwise, holes
// (islands) clockwise. `classify(outsideCorners)` gives each segment a type.
// Diagonal-only contacts are treated as separate (matches 4-connectivity).
export function contour(mask, nx, ny, grid, classify = () => 'closed') {
  const v = (i, j) => (i >= 0 && i < nx && j >= 0 && j < ny ? mask[j * nx + i] : 0);
  // corners of square (i, j): a top-left, b top-right, c bottom-right, d bottom-left
  // edges: 0 top (a-b), 1 right (b-c), 2 bottom (c-d), 3 left (d-a)
  const cornersOf = (i, j) => [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]];
  const edgeCorners = [[0, 1], [1, 2], [2, 3], [3, 0]];
  // global id of an edge midpoint: horizontal edges and vertical edges
  const H = (i, j) => 2 * ((j + 1) * (nx + 2) + (i + 1));
  const V = (i, j) => H(i, j) + 1;
  const edgeId = (i, j, e) => [H(i, j), V(i + 1, j), H(i, j + 1), V(i, j)][e];
  const mid = (i, j, e) => {
    const [p, q] = edgeCorners[e].map(c => cornersOf(i, j)[c]);
    return [grid.x((p[0] + q[0]) / 2), grid.y((p[1] + q[1]) / 2)];
  };

  const segs = new Map(); // start edge id -> segment
  for (let j = -1; j < ny; j++)
    for (let i = -1; i < nx; i++) {
      const cs = cornersOf(i, j);
      const val = cs.map(([a, b]) => v(a, b));
      const inside = val.reduce((s, x) => s + x, 0);
      if (inside === 0 || inside === 4) continue;
      const cut = []; // edges crossed by the contour
      for (let e = 0; e < 4; e++) {
        const [p, q] = edgeCorners[e];
        if (val[p] !== val[q]) cut.push(e);
      }
      // pair the crossed edges into segments
      let pairs;
      if (cut.length === 2) pairs = [cut];
      else pairs = val[0] ? [[3, 0], [1, 2]] : [[0, 1], [2, 3]]; // saddle: cut off the inside corners
      const outside = cs.filter((_, c) => !val[c]);
      const type = classify(outside);
      for (const [e1, e2] of pairs) {
        let p = mid(i, j, e1), q = mid(i, j, e2);
        // reference point: inside corners' centroid (or the corner shared by both edges)
        const shared = edgeCorners[e1].find(c => edgeCorners[e2].includes(c));
        let ref, refInside;
        if (shared !== undefined) { ref = cs[shared]; refInside = val[shared]; }
        else {
          const ins = cs.filter((_, c) => val[c]);
          ref = [ins.reduce((s, c) => s + c[0], 0) / ins.length, ins.reduce((s, c) => s + c[1], 0) / ins.length];
          refInside = 1;
        }
        const rx = grid.x(ref[0]), ry = grid.y(ref[1]);
        const cross = (q[0] - p[0]) * (ry - p[1]) - (q[1] - p[1]) * (rx - p[0]);
        let a = edgeId(i, j, e1), b = edgeId(i, j, e2);
        if ((cross > 0) !== !!refInside) { [p, q] = [q, p]; [a, b] = [b, a]; }
        segs.set(a, { from: a, to: b, p, type });
      }
    }

  const rings = [];
  for (const start of [...segs.keys()]) {
    if (!segs.has(start)) continue;
    const pts = [], type = [];
    let id = start;
    while (segs.has(id)) {
      const s = segs.get(id);
      segs.delete(id);
      pts.push(s.p); type.push(s.type);
      id = s.to;
    }
    rings.push({ pts, type });
  }
  return rings;
}
