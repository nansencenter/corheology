// Convert a CS2SMOS sea-ice thickness NetCDF file (AWI, EASE2 12.5 km, LAEA north)
// into compact JSON on the same 25 km grid as the SIC files (2 x 2 block mean).
//
//   node tools/sit_to_json.mjs input.nc data/sit.json [halfWidthKm=3000]
//
// Needs `ncdump`. Output `sit` is base64 of a little-endian Uint16Array,
// row-major, first row = northernmost: thickness in mm; 65535 = no data
// (land, lake or land ice in all four 12.5 km cells).
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';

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
const nx = xc.length;
const dx = 25000, nOut = Math.round(2 * halfM / dx);
const x0 = -halfM + dx / 2, y0 = halfM - dx / 2;
// index of the 12.5 km cell whose centre is (x, y)
const col = x => Math.round((x - xc[0]) / (xc[1] - xc[0]));
const row = y => Math.round((y - yc[0]) / (yc[1] - yc[0]));

const out = new Uint16Array(nOut * nOut);
for (let j = 0; j < nOut; j++)
  for (let i = 0; i < nOut; i++) {
    const X = x0 + i * dx, Y = y0 - j * dx;
    let sum = 0, n = 0;
    for (const ox of [-6250, 6250]) for (const oy of [-6250, 6250]) {
      const k = row(Y + oy) * nx + col(X + ox);
      if (flag[k] === 2 || flag[k] === 3 || Number.isNaN(sit[k])) continue;
      sum += flag[k] === 1 ? 0 : sit[k]; n++;
    }
    out[j * nOut + i] = n ? Math.min(65534, Math.round(1000 * sum / n)) : 65535;
  }

const header = execFileSync('ncdump', ['-h', input]).toString();
const attr = name => header.match(new RegExp(`\\s:${name} = "([^"]*)"`))?.[1];
const bytes = new Uint8Array(out.buffer); // little-endian on all common machines
const json = {
  source: `${attr('title')} (AWI CS2SMOS v${attr('product_version')}). ${attr('references')}`,
  period: `${attr('time_coverage_start')?.slice(0, 10)} to ${attr('time_coverage_end')?.slice(0, 10)}`,
  proj: '+proj=laea +lat_0=90 +lon_0=0 +datum=WGS84',
  nx: nOut, ny: nOut, dx, x0, y0,
  units: 'mm', nodata: 65535,
  sit: Buffer.from(bytes).toString('base64'),
};
writeFileSync(output, JSON.stringify(json));
console.log(`${output}: ${nOut} x ${nOut} cells, ${(JSON.stringify(json).length / 1024).toFixed(0)} KB, period ${json.period}`);
