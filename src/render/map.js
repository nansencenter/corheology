// Draws the Arctic map: SIC field, land, model domain, boundaries, graticule.
// Everything is drawn in model coordinates (LAEA x, y in metres) through one
// view transform, so later layers (mesh, ice fields) can reuse `view`.

import { LAND, fromLatLon } from '../geo/grid.js';
import { CLOSED } from '../mesh/generate.js';

const C = {
  ocean: [11, 42, 63], land: [62, 60, 52],
  closed: '#f08a4b', open: '#4fd2ff', mesh: 'rgba(30, 70, 110, 0.55)', grat: 'rgba(255,255,255,0.22)', coast: '#c9d1c4',
};

export function createMap(canvas) {
  const ctx = canvas.getContext('2d');
  let grid, domain, coast, mesh, sicImage, maskImage;
  const layers = { sic: true, domain: true, mesh: true, boundary: true, graticule: true };
  const view = { cx: 0, cy: 0, scale: 1 }; // metres -> CSS px

  function setData(g, d, coastRings, m) {
    if (g !== grid) { grid = g; sicImage = makeSicImage(g); }
    domain = d; coast = coastRings; mesh = m;
    maskImage = makeMaskImage(g, d.mask);
    draw();
  }

  function fit() {
    const { width, height } = canvas.getBoundingClientRect();
    const r = fromLatLon(62, 0)[1] * -1; // show a little beyond 65N
    view.scale = Math.min(width, height) / (2 * r);
    view.cx = width / 2; view.cy = height / 2;
  }

  const sx = x => view.cx + x * view.scale;
  const sy = y => view.cy - y * view.scale;
  const toModel = (px, py) => [(px - view.cx) / view.scale, (view.cy - py) / view.scale];

  function draw() {
    const dpr = devicePixelRatio || 1;
    const { width, height } = canvas.getBoundingClientRect();
    canvas.width = Math.round(width * dpr); canvas.height = Math.round(height * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    fit();
    ctx.fillStyle = `rgb(${C.ocean})`;
    ctx.fillRect(0, 0, width, height);
    if (!grid) return;

    const left = sx(grid.x0 - grid.dx / 2), top = sy(grid.y0 + grid.dx / 2);
    const size = grid.nx * grid.dx * view.scale;
    ctx.imageSmoothingEnabled = false;
    if (layers.sic) ctx.drawImage(sicImage, left, top, size, size);
    else ctx.drawImage(makeLandOnly(), left, top, size, size);
    if (layers.domain) ctx.drawImage(maskImage, left, top, size, size);

    if (layers.graticule) drawGraticule();
    path(coast, C.coast, 1);
    if (mesh && layers.mesh) drawMesh();
    if (layers.boundary) (mesh ? drawMeshBoundary() : drawBoundary());
  }

  function drawMesh() {
    const { x, y, tri } = mesh;
    ctx.strokeStyle = C.mesh; ctx.lineWidth = 0.6;
    ctx.beginPath();
    for (let k = 0; k < tri.length; k += 3) {
      const a = tri[k], b = tri[k + 1], c = tri[k + 2];
      ctx.moveTo(sx(x[a]), sy(y[a])); ctx.lineTo(sx(x[b]), sy(y[b]));
      ctx.lineTo(sx(x[c]), sy(y[c])); ctx.closePath();
    }
    ctx.stroke();
  }

  // boundary edges of the mesh, coloured by type
  function drawMeshBoundary() {
    const { x, y, edges, edgeType } = mesh;
    for (const t of [2, CLOSED]) {
      const type = t === CLOSED ? 'closed' : 'open';
      ctx.strokeStyle = C[type];
      ctx.lineWidth = type === 'closed' ? 2.5 : 2;
      ctx.setLineDash(type === 'open' ? [6, 4] : []);
      // chain edges into polylines so the dash pattern runs continuously
      const next = new Map(), ends = new Set();
      for (let k = 0; k < edgeType.length; k++) {
        if (edgeType[k] !== t) continue;
        next.set(edges[2 * k], edges[2 * k + 1]); ends.add(edges[2 * k + 1]);
      }
      const starts = [...next.keys()].filter(a => !ends.has(a));
      ctx.beginPath();
      for (const s0 of [...starts, ...next.keys()]) {
        if (!next.has(s0)) continue;
        ctx.moveTo(sx(x[s0]), sy(y[s0]));
        for (let a = s0; next.has(a);) {
          const b = next.get(a); next.delete(a);
          ctx.lineTo(sx(x[b]), sy(y[b])); a = b;
        }
      }
      ctx.stroke();
    }
    ctx.setLineDash([]);
  }

  let landOnly;
  function makeLandOnly() {
    if (landOnly) return landOnly;
    landOnly = makeImage(grid, v => (v === LAND ? [...C.land, 255] : [...C.ocean, 255]));
    return landOnly;
  }

  function path(rings, color, width, dash = []) {
    ctx.strokeStyle = color; ctx.lineWidth = width; ctx.setLineDash(dash);
    ctx.beginPath();
    for (const r of rings) {
      r.pts.forEach(([x, y], k) => (k ? ctx.lineTo(sx(x), sy(y)) : ctx.moveTo(sx(x), sy(y))));
      ctx.closePath();
    }
    ctx.stroke(); ctx.setLineDash([]);
  }

  function drawBoundary() {
    // group consecutive segments of the same type into polylines
    for (const type of ['open', 'closed']) {
      ctx.strokeStyle = C[type];
      ctx.lineWidth = type === 'closed' ? 2.5 : 2;
      ctx.setLineDash(type === 'open' ? [6, 4] : []);
      ctx.beginPath();
      for (const r of domain.rings) {
        const n = r.pts.length;
        for (let s = 0; s < n; s++) {
          if (r.type[s] !== type) continue;
          const p = r.pts[s], q = r.pts[(s + 1) % n];
          if (r.type[(s - 1 + n) % n] !== type || s === 0) ctx.moveTo(sx(p[0]), sy(p[1]));
          ctx.lineTo(sx(q[0]), sy(q[1]));
        }
      }
      ctx.stroke();
    }
    ctx.setLineDash([]);
  }

  function drawGraticule() {
    ctx.strokeStyle = C.grat; ctx.lineWidth = 1;
    ctx.fillStyle = 'rgba(255,255,255,0.6)'; ctx.font = '12px system-ui, sans-serif';
    for (const lat of [65, 70, 80]) {
      const r = -fromLatLon(lat, 0)[1] * view.scale;
      ctx.setLineDash(lat === domain.opts.minLat ? [2, 4] : []);
      ctx.beginPath(); ctx.arc(view.cx, view.cy, r, 0, 2 * Math.PI); ctx.stroke();
      const [x, y] = fromLatLon(lat, 135);
      ctx.fillText(`${lat}°N`, sx(x) + 3, sy(y) - 3);
    }
    ctx.setLineDash([]);
    for (let lon = -180; lon < 180; lon += 30) {
      const [x0, y0] = fromLatLon(88, lon), [x1, y1] = fromLatLon(62, lon);
      ctx.beginPath(); ctx.moveTo(sx(x0), sy(y0)); ctx.lineTo(sx(x1), sy(y1)); ctx.stroke();
    }
    for (const lon of [0, 90, 180, -90]) {
      const [x, y] = fromLatLon(61, lon);
      const label = lon === 0 ? '0°' : lon === 180 ? '180°' : `${Math.abs(lon)}°${lon > 0 ? 'E' : 'W'}`;
      ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
      ctx.fillText(label, sx(x), sy(y));
      ctx.textAlign = 'start'; ctx.textBaseline = 'alphabetic';
    }
  }

  const ro = new ResizeObserver(() => draw());
  ro.observe(canvas);

  return { setData, draw, layers, view, toModel };
}

function makeImage(grid, color) {
  const c = document.createElement('canvas');
  c.width = grid.nx; c.height = grid.ny;
  const g = c.getContext('2d');
  const img = g.createImageData(grid.nx, grid.ny);
  for (let k = 0; k < grid.sic.length; k++) img.data.set(color(grid.sic[k], k), 4 * k);
  g.putImageData(img, 0, 0);
  return c;
}

// ocean -> white with concentration; land grey
function makeSicImage(grid) {
  return makeImage(grid, v => {
    if (v === LAND) return [...C.land, 255];
    const t = v / 100;
    return [
      Math.round(C.ocean[0] + t * (236 - C.ocean[0])),
      Math.round(C.ocean[1] + t * (244 - C.ocean[1])),
      Math.round(C.ocean[2] + t * (250 - C.ocean[2])),
      255,
    ];
  });
}

// darken water outside the model domain
function makeMaskImage(grid, mask) {
  return makeImage(grid, (v, k) => (v === LAND || mask[k] ? [0, 0, 0, 0] : [10, 40, 70, 120]));
}
