// Convert a CS2SMOS sea-ice thickness NetCDF file (AWI, EASE2 12.5 km, LAEA north)
// into compact JSON on the same 25 km grid as the SIC files. The product gives
// slab thickness (thickness of the ice itself), so each 25 km cell is the mean
// of its 2 x 2 sub-cells that have ice, not counting open water as 0 m.
//
//   node tools/sit_to_json.mjs input.nc data/sit.json [halfWidthKm=3000]
//
// The satellite pole hole (no data around 90°N) is filled by linear
// interpolation from the valid cells around it, before averaging.
//
// Needs `ncdump`. Output `sit` is base64 of a little-endian Uint16Array,
// row-major, first row = northernmost: thickness in mm; 65535 = no data
// (land, lake or land ice in all four 12.5 km cells).
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import Delaunator from '../src/vendor/delaunator.js';

const [input, output, half = '3000'] = process.argv.slice(2);
if (!input || !output) {
  console.error('usage: node tools/sit_to_json.mjs input.nc output.json [halfWidthKm]');
  process.exit(1);
}
const halfM = Number(half) * 1000;

function readVar(name) {
  const txt = execFileSync('ncdump', ['-v', name, input], { maxBuffer: 1 << 29 }).toString();
  const body = txt.slice(txt.indexOf('data:'));
  const start = body.indexOf(name + ' =') + name.length + 2;
  return body.slice(start, body.indexOf(';', start))
    .split(',').map(s => s.trim()).map(s => (s === '_' || s === 'NaN' ? NaN : Number(s)));
}

const xc = readVar('xc'), yc = readVar('yc');   // m, 12.5 km
const sit = readVar('sea_ice_thickness');
const flag = readVar('status_flag');            // 0 nominal, 1 open ocean, 2 land/lake/land ice, 3 failed
const nx = xc.length, ny = yc.length;
const valid = k => (flag[k] === 0 || flag[k] === 1) && !Number.isNaN(sit[k]);
const filled = fillPoleHole();

// Linear interpolation over the pole hole: the connected no-data region that
// contains the cells next to the pole, filled from a Delaunay triangulation of
// the valid cells bordering it (like griddata(..., method='linear')).
function fillPoleHole() {
  const ci = xc.findIndex(x => x > 0) - 1, cj = yc.findIndex(y => y < 0) - 1;
  const hole = new Set(), stack = [];
  for (const [i, j] of [[ci, cj], [ci + 1, cj], [ci, cj + 1], [ci + 1, cj + 1]]) {
    const k = j * nx + i;
    if (!valid(k) && !hole.has(k)) { hole.add(k); stack.push(k); }
  }
  while (stack.length) {
    const k = stack.pop(), i = k % nx, j = (k - i) / nx;
    for (const [a, b] of [[i + 1, j], [i - 1, j], [i, j + 1], [i, j - 1]]) {
      const m = b * nx + a;
      if (a >= 0 && b >= 0 && a < nx && b < ny && !valid(m) && !hole.has(m)) { hole.add(m); stack.push(m); }
    }
  }
  if (!hole.size) return 0;
  if (hole.size > 5000) throw new Error(`pole hole of ${hole.size} cells: is the area around the pole land?`);
  // valid cells bordering the hole (8 neighbours)
  const ring = new Set();
  for (const k of hole) {
    const i = k % nx, j = (k - i) / nx;
    for (let b = j - 1; b <= j + 1; b++) for (let a = i - 1; a <= i + 1; a++) {
      const m = b * nx + a;
      if (valid(m)) ring.add(m);
    }
  }
  const pts = [...ring], P = pts.flatMap(k => [k % nx, Math.floor(k / nx)]);
  const t = new Delaunator(P).triangles;
  for (const k of hole) {
    const px = k % nx, py = (k - px) / nx;
    for (let e = 0; e < t.length; e += 3) {
      const [a, b, c] = [t[e], t[e + 1], t[e + 2]];
      const [ax, ay, bx, by, cx, cy] = [P[2 * a], P[2 * a + 1], P[2 * b], P[2 * b + 1], P[2 * c], P[2 * c + 1]];
      const d = (by - cy) * (ax - cx) + (cx - bx) * (ay - cy);
      const wa = ((by - cy) * (px - cx) + (cx - bx) * (py - cy)) / d;
      const wb = ((cy - ay) * (px - cx) + (ax - cx) * (py - cy)) / d;
      const wc = 1 - wa - wb;
      if (wa < -1e-9 || wb < -1e-9 || wc < -1e-9) continue;
      const v = k => (flag[k] === 1 ? 0 : sit[k]);
      sit[k] = wa * v(pts[a]) + wb * v(pts[b]) + wc * v(pts[c]);
      flag[k] = 0;
      break;
    }
  }
  return hole.size;
}
const dx = 25000, nOut = Math.round(2 * halfM / dx);
const x0 = -halfM + dx / 2, y0 = halfM - dx / 2;
// index of the 12.5 km cell whose centre is (x, y)
const col = x => Math.round((x - xc[0]) / (xc[1] - xc[0]));
const row = y => Math.round((y - yc[0]) / (yc[1] - yc[0]));

const out = new Uint16Array(nOut * nOut);
for (let j = 0; j < nOut; j++)
  for (let i = 0; i < nOut; i++) {
    const X = x0 + i * dx, Y = y0 - j * dx;
    // slab thickness: average over the sub-cells that have ice; 0 if there is
    // only open water; no data if all four are land
    let sum = 0, nIce = 0, nWater = 0;
    for (const ox of [-6250, 6250]) for (const oy of [-6250, 6250]) {
      const k = row(Y + oy) * nx + col(X + ox);
      if (flag[k] === 2 || flag[k] === 3 || Number.isNaN(sit[k])) continue;
      nWater++;
      if (flag[k] === 0 && sit[k] > 0) { sum += sit[k]; nIce++; }
    }
    out[j * nOut + i] = !nWater ? 65535 : nIce ? Math.min(65534, Math.round(1000 * sum / nIce)) : 0;
  }

const header = execFileSync('ncdump', ['-h', input]).toString();
const attr = name => header.match(new RegExp(`\\s:${name} = "([^"]*)"`))?.[1];
const bytes = new Uint8Array(out.buffer); // little-endian on all common machines
const json = {
  source: `${attr('title')} (AWI CS2SMOS v${attr('product_version')}). ${attr('references')}` +
    (filled ? ` Pole hole (${filled} cells of 12.5 km) filled by linear interpolation.` : ''),
  period: `${attr('time_coverage_start')?.slice(0, 10)} to ${attr('time_coverage_end')?.slice(0, 10)}`,
  proj: '+proj=laea +lat_0=90 +lon_0=0 +datum=WGS84',
  nx: nOut, ny: nOut, dx, x0, y0,
  units: 'mm', nodata: 65535,
  sit: Buffer.from(bytes).toString('base64'),
};
writeFileSync(output, JSON.stringify(json));
console.log(`${output}: ${nOut} x ${nOut} cells, ${(JSON.stringify(json).length / 1024).toFixed(0)} KB, ` +
  `period ${json.period}, pole hole filled: ${filled} cells`);
