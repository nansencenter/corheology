// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid, toLatLon, fromLatLon, LAND } from '../src/geo/grid.js';
import { buildDomain } from '../src/geo/domain.js';

const grid = makeGrid(JSON.parse(readFileSync(new URL('../data/sic_19980315.json', import.meta.url))));
const dom = buildDomain(grid);

const area = pts => pts.reduce((s, p, k) => {
  const q = pts[(k + 1) % pts.length];
  return s + p[0] * q[1] - q[0] * p[1];
}, 0) / 2;

test('projection round trip', () => {
  for (const [lat, lon] of [[65, 0], [80, 90], [70, -150]]) {
    const [la, lo] = toLatLon(...fromLatLon(lat, lon));
    assert.ok(Math.abs(la - lat) < 1e-9 && Math.abs(lo - lon) < 1e-9);
  }
});

test('domain cells are water, north of 65N, near ice', () => {
  const { nx, ny } = grid;
  for (let j = 0; j < ny; j++)
    for (let i = 0; i < nx; i++) {
      if (!dom.mask[j * nx + i]) continue;
      assert.notEqual(grid.sic[j * nx + i], LAND);
      assert.ok(toLatLon(grid.x(i), grid.y(j))[0] >= 65);
    }
  assert.ok(dom.stats.areaKm2 > 5e6, `area ${dom.stats.areaKm2}`);
});

test('outline: one outer ring (CCW), the rest are holes (CW), area matches', () => {
  const areas = dom.rings.map(r => area(r.pts));
  const outer = areas.filter(a => a > 0);
  assert.equal(outer.length, 1);
  const total = areas.reduce((s, a) => s + a, 0) / 1e6;
  // contour through cell centres: within a perimeter * dx/2 band of the cell area
  assert.ok(Math.abs(total - dom.stats.areaKm2) < 0.1 * dom.stats.areaKm2, `${total} vs ${dom.stats.areaKm2}`);
});

test('both closed and open boundaries exist', () => {
  assert.ok(dom.stats.closedKm > 1000 && dom.stats.openKm > 1000, JSON.stringify(dom.stats));
});

test('margin 0 shrinks the domain, lower latitude grows it', () => {
  assert.ok(buildDomain(grid, { marginKm: 0 }).stats.areaKm2 < dom.stats.areaKm2);
  assert.ok(buildDomain(grid, { minLat: 60 }).stats.areaKm2 > dom.stats.areaKm2);
});
