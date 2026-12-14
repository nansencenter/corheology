// Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { makeGrid } from '../src/geo/grid.js';
import { buildDomain } from '../src/geo/domain.js';
import { generateMesh, CLOSED, OPEN } from '../src/mesh/generate.js';

const grid = makeGrid(JSON.parse(readFileSync(new URL('../data/sic_19980315.json', import.meta.url))));
const domain = buildDomain(grid);
const h = 50e3;
const mesh = generateMesh(domain, { h });
const { x, y, tri, bnd, edges, edgeType, stats } = mesh;

test('triangles are counter-clockwise and not degenerate', () => {
  for (let k = 0; k < tri.length; k += 3) {
    const [a, b, c] = [tri[k], tri[k + 1], tri[k + 2]];
    const area = ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2;
    assert.ok(area > 0.01 * h * h, `triangle ${k / 3} area ${area}`);
  }
});

test('mean edge length is close to the requested resolution, angles are healthy', () => {
  assert.ok(Math.abs(stats.edgeMeanKm - h / 1e3) < 0.1 * h / 1e3, `mean ${stats.edgeMeanKm}`);
  assert.ok(stats.edgeMaxKm < 2 * h / 1e3, `max ${stats.edgeMaxKm}`);
  assert.ok(stats.minAngle > 15, `min angle ${stats.minAngle}`);
});

test('mesh covers the domain', () => {
  assert.ok(Math.abs(stats.areaKm2 - domain.stats.areaKm2) < 0.03 * domain.stats.areaKm2,
    `${stats.areaKm2} vs ${domain.stats.areaKm2}`);
});

test('every node is used; boundary edges are typed and lie on boundary nodes', () => {
  const used = new Uint8Array(x.length);
  for (const v of tri) used[v] = 1;
  assert.ok(used.every(u => u === 1));
  assert.ok(edgeType.includes(CLOSED) && edgeType.includes(OPEN));
  for (let k = 0; k < edgeType.length; k++) {
    const a = edges[2 * k], b = edges[2 * k + 1];
    assert.ok(bnd[a] && bnd[b], `boundary edge ${k} has an interior node`);
    if (edgeType[k] === OPEN) assert.ok(bnd[a] === OPEN && bnd[b] === OPEN);
  }
});

test('same seed gives the same mesh, another seed a different one', () => {
  const again = generateMesh(domain, { h });
  assert.deepEqual(again.tri, tri);
  assert.notDeepEqual(generateMesh(domain, { h, seed: 2 }).x, x);
});
