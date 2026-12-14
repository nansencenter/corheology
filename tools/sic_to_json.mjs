// Convert an OSI SAF sea-ice concentration NetCDF file (EASE2 25 km, LAEA north)
// into a compact JSON file the browser can load.
//
//   node tools/sic_to_json.mjs input.nc data/sic.json [halfWidthKm=3000]
//
// Needs `ncdump` (brew install netcdf / apt install netcdf-bin).
// Output: a square crop centred on the pole. `sic` is base64 of a Uint8Array,
// row-major, first row = northernmost y (largest y), values:
//   0..100  sea-ice concentration, %
//   255     land or lake (status_flag bits 1 or 2), a closed boundary for the model
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';

const [input, output, half = '3000'] = process.argv.slice(2);
if (!input || !output) {
  console.error('usage: node tools/sic_to_json.mjs input.nc output.json [halfWidthKm]');
  process.exit(1);
}
const halfKm = Number(half);

function readVar(name) {
  const txt = execFileSync('ncdump', ['-v', name, input], { maxBuffer: 1 << 28 }).toString();
  const body = txt.slice(txt.indexOf('data:'));
  const start = body.indexOf(name + ' =') + name.length + 2;
  return body.slice(start, body.indexOf(';', start))
    .split(',').map(s => s.trim()).map(s => (s === '_' ? NaN : Number(s)));
}

const xc = readVar('xc'), yc = readVar('yc');
const conc = readVar('ice_conc');       // raw ints, scale 0.01 -> %
const flag = readVar('status_flag');
const nx = xc.length;

const cols = xc.map((x, i) => [x, i]).filter(([x]) => Math.abs(x) <= halfKm).map(([, i]) => i);
const rows = yc.map((y, j) => [y, j]).filter(([y]) => Math.abs(y) <= halfKm).map(([, j]) => j);

const out = new Uint8Array(cols.length * rows.length);
let k = 0;
for (const j of rows) {
  for (const i of cols) {
    const n = j * nx + i;
    const f = flag[n];
    const isLand = Number.isNaN(conc[n]) || (f & 1) || (f & 2);
    out[k++] = isLand ? 255 : Math.max(0, Math.min(100, Math.round(conc[n] / 100)));
  }
}

const date = input.match(/(\d{8})\d{4}\.nc$/)?.[1] ?? '';
const header = execFileSync('ncdump', ['-h', input]).toString();
const attr = name => header.match(new RegExp(`\\s:${name} = "([^"]*)"`))?.[1];
const json = {
  source: [attr('title'), attr('product_id') && `(${attr('product_id')})`, attr('doi') && `doi:${attr('doi')}`]
    .filter(Boolean).join(' '),
  copyright: 'Copyright EUMETSAT',
  date: date && `${date.slice(0, 4)}-${date.slice(4, 6)}-${date.slice(6)}`,
  proj: '+proj=laea +lat_0=90 +lon_0=0 +datum=WGS84',
  nx: cols.length,
  ny: rows.length,
  dx: 25000,                        // m
  x0: xc[cols[0]] * 1000,           // m, centre of first column
  y0: yc[rows[0]] * 1000,           // m, centre of first row (north)
  sic: Buffer.from(out).toString('base64'),
};
writeFileSync(output, JSON.stringify(json));
console.log(`${output}: ${json.nx} x ${json.ny} cells, ${(JSON.stringify(json).length / 1024).toFixed(0)} KB`);
