// Draws the Arctic map: SIC background, land, model domain, boundaries,
// graticule, and the running model (ice fields on the moving mesh or, in the nodal
// scheme, on the Voronoi cells of the nodes or the edges between them; drift arrows).
// Everything is drawn in model coordinates (LAEA x, y in metres) through one
// view transform, so later layers (mesh, ice fields) can reuse `view`.
// The view can be zoomed (wheel, pinch) and panned (drag); double-click resets.

import { LAND, fromLatLon } from '../geo/grid.js';
import { CLOSED } from '../mesh/generate.js';

const C = {
  ocean: [11, 42, 63], land: [62, 60, 52],
  closed: '#f08a4b', open: '#4fd2ff', mesh: 'rgba(20, 40, 60, 0.35)', grat: 'rgba(255,255,255,0.22)', coast: '#c9d1c4',
};

export function createMap(canvas) {
  const ctx = canvas.getContext('2d');
  let grid, domain, coast, mesh, model, sicImage, maskImage;
  const layers = {
    sic: false, domain: true, field: 'effective', mesh: true, arrows: true,
    boundary: true, graticule: true,
  };
  const view = { cx: 0, cy: 0, scale: 1 }; // metres -> CSS px
  // user zoom and pan: `zoom` times the whole-Arctic scale, `center` = model
  // point (m) at the middle of the canvas
  const user = { zoom: 1, center: [0, 0] };
  const ZOOM_MIN = 0.5, ZOOM_MAX = 200;

  // g: satellite grid (null for idealised setups, see geo/idealized.js)
  function setData(g, d, coastRings, m) {
    if (g !== grid) { grid = g; sicImage = g ? makeSicImage(g) : null; landOnly = null; }
    domain = d; coast = coastRings; mesh = m;
    maskImage = g ? makeMaskImage(g, d.mask) : null;
    draw();
  }

  // live model state: { x, y, u, v, tri, c, h }, with the cells of the nodes
  // (cellStart, cellX, cellY, cellSide: model/nodal.js) if c and h are per node, and
  // `edges` if damage, stress and deformation belong to the edges between the nodes
  function setModel(state) { model = state; draw(); }

  const R_FIT = -fromLatLon(62, 0)[1];     // whole view: a little beyond 65N
  // half-size of the whole view: the Arctic, or an idealised domain (centred on 0, 0)
  const fitR = () => (domain?.extent
    ? 0.6 * Math.max(domain.extent.x1 - domain.extent.x0, domain.extent.y1 - domain.extent.y0) : R_FIT);
  function fit() {
    const { width, height } = canvas.getBoundingClientRect();
    view.scale = Math.min(width, height) / (2 * fitR()) * user.zoom;
    view.cx = width / 2 - user.center[0] * view.scale;
    view.cy = height / 2 + user.center[1] * view.scale;
  }

  const sx = x => view.cx + x * view.scale;
  const sy = y => view.cy - y * view.scale;
  const toModel = (px, py) => [(px - view.cx) / view.scale, (view.cy - py) / view.scale];

  // visible part of the model plane (m), with a margin, for skipping off-screen triangles
  let vis = { x0: -Infinity, x1: Infinity, y0: -Infinity, y1: Infinity };
  function visibleBox(width, height) {
    const m = 20, [x0, y1] = toModel(-m, -m), [x1, y0] = toModel(width + m, height + m);
    vis = { x0, x1, y0, y1 };
  }
  const offscreen = (x, y, a, b, c) =>
    (x[a] < vis.x0 && x[b] < vis.x0 && x[c] < vis.x0) || (x[a] > vis.x1 && x[b] > vis.x1 && x[c] > vis.x1) ||
    (y[a] < vis.y0 && y[b] < vis.y0 && y[c] < vis.y0) || (y[a] > vis.y1 && y[b] > vis.y1 && y[c] > vis.y1);

  function edgeOffscreen({ x, y, edges: { node } }, e) {
    const a = node[4 * e], b = node[4 * e + 1], c = node[4 * e + 2], d = node[4 * e + 3];
    return offscreen(x, y, a, b, c) && (d < 0 || offscreen(x, y, a, b, d));
  }
  function cellOffscreen({ cellStart, cellX, cellY }, i) {
    let beyond = 15;                             // edges of the screen that all corners are beyond
    for (let k = cellStart[i]; k < cellStart[i + 1]; k++)
      beyond &= (cellX[k] < vis.x0) | (cellX[k] > vis.x1) << 1 | (cellY[k] < vis.y0) << 2 | (cellY[k] > vis.y1) << 3;
    return beyond !== 0;
  }

  function draw() {
    const dpr = devicePixelRatio || 1;
    const { width, height } = canvas.getBoundingClientRect();
    canvas.width = Math.round(width * dpr); canvas.height = Math.round(height * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    fit();
    visibleBox(width, height);
    ctx.fillStyle = `rgb(${C.ocean})`;
    ctx.fillRect(0, 0, width, height);
    if (!grid && !domain) return;

    if (grid) {
      const left = sx(grid.x0 - grid.dx / 2), top = sy(grid.y0 + grid.dx / 2);
      const size = grid.nx * grid.dx * view.scale;
      ctx.imageSmoothingEnabled = false;
      if (layers.sic) ctx.drawImage(sicImage, left, top, size, size);
      else ctx.drawImage(makeLandOnly(), left, top, size, size);
      if (layers.domain) ctx.drawImage(maskImage, left, top, size, size);
      if (layers.graticule) drawGraticule();
      path(coast, C.coast, 1);
    } else if (layers.domain) {
      // idealised setup: water outside the domain shaded, as on the Arctic map
      // (closed walls are drawn with the boundary)
      ctx.fillStyle = 'rgba(10, 40, 70, 0.47)';
      ctx.beginPath();
      ctx.rect(0, 0, width, height);
      for (const r of domain.rings) {
        r.pts.forEach(([x, y], k) => (k ? ctx.lineTo(sx(x), sy(y)) : ctx.moveTo(sx(x), sy(y))));
        ctx.closePath();
      }
      ctx.fill('evenodd');
    }
    if (model && FIELDS[layers.field]) drawField(FIELDS[layers.field]);
    if (mesh && layers.mesh) { if (onEdges(FIELDS[layers.field])) drawEdges(); else drawMesh(model ?? mesh); }
    if (layers.boundary) (mesh ? drawMeshBoundary() : drawBoundary());
    if (model && layers.arrows) drawArrows();
    if (model && FIELDS[layers.field]) drawColorbar(FIELDS[layers.field], width, height);
  }

  // does field F belong to the edges between the nodes?
  const onEdges = F => !!model?.edges?.[F?.of];

  // ice by value; open water shows the ocean
  function drawField(F) {
    const { x, y, tri, c, cellStart, cellX, cellY, edges } = model;
    if (!cellStart) {
      fill(F, model, c.length, e => c[e] > 0 && !offscreen(x, y, tri[3 * e], tri[3 * e + 1], tri[3 * e + 2]), e => {
        const a = tri[3 * e], b = tri[3 * e + 1], c = tri[3 * e + 2];
        ctx.moveTo(sx(x[a]), sy(y[a])); ctx.lineTo(sx(x[b]), sy(y[b]));
        ctx.lineTo(sx(x[c]), sy(y[c]));
      });
      return;
    }
    // where the field belongs to the edges, a cell is drawn, below them, only at the ice edge:
    // its edges do not reach into triangles that touch open water
    const some = onEdges(F) ? new Uint8Array(c.length) : null;
    if (some) for (let q = 0; q < tri.length; q += 3) {
      if (!(c[tri[q]] > 0 && c[tri[q + 1]] > 0 && c[tri[q + 2]] > 0)) some[tri[q]] = some[tri[q + 1]] = some[tri[q + 2]] = 1;
    }
    fill(F, model, c.length, i => c[i] > 0 && (!some || some[i]) && !cellOffscreen(model, i), i => {
      const q0 = cellStart[i];
      ctx.moveTo(sx(cellX[q0]), sy(cellY[q0]));
      for (let q = q0 + 1; q < cellStart[i + 1]; q++) ctx.lineTo(sx(cellX[q]), sy(cellY[q]));
    });
    if (some) fill(F, edges, edges.node.length / 4, e => !edgeOffscreen(model, e), e => {
      const [a, b, left, right] = edgeCorners(e);
      ctx.moveTo(a[0], a[1]);
      if (right) ctx.lineTo(right[0], right[1]);
      ctx.lineTo(b[0], b[1]); ctx.lineTo(left[0], left[1]);
    });
  }

  // Edge e stands for a diamond between its two nodes, up to the middles of the triangles beside it (the third part
  // of each, see numerics/edges.js). Its corners on the screen: the nodes, and the middles on the left and on the
  // right; the last is null where only one triangle is in the ice
  function edgeCorners(e) {
    const { x, y, edges: { node } } = model, [a, b, c, d] = node.subarray(4 * e, 4 * e + 4);
    const middle = k => [sx((x[a] + x[b] + x[k]) / 3), sy((y[a] + y[b] + y[k]) / 3)];
    return [[sx(x[a]), sy(y[a])], [sx(x[b]), sy(y[b])], middle(c), d < 0 ? null : middle(d)];
  }

  // Fill the shapes e < n that are visible(e) by the value of F in m; they are grouped into
  // colour bins (fast). trace(e) adds the shape to the path
  function fill(F, m, n, visible, trace) {
    const NB = 48, bins = Array.from({ length: NB }, () => []);
    for (let e = 0; e < n; e++) {
      if (!visible(e)) continue;
      const t = (F.value(m, e) - F.min) / (F.max - F.min);
      bins[Math.max(0, Math.min(NB - 1, Math.floor(t * NB)))].push(e);
    }
    // Chrome slows down sharply on paths with many sub-paths, so each bin is
    // filled in chunks of CHUNK shapes (about 30x faster at 10 km).
    const CHUNK = 200;
    ctx.lineWidth = 0.5;
    bins.forEach((list, b) => {
      if (!list.length) return;
      ctx.fillStyle = ctx.strokeStyle = rgb(F.cmap((b + 0.5) / NB));
      for (let k0 = 0; k0 < list.length; k0 += CHUNK) {
        const k1 = Math.min(list.length, k0 + CHUNK);
        ctx.beginPath();
        for (let k = k0; k < k1; k++) { trace(list[k]); ctx.closePath(); }
        ctx.fill();
        ctx.stroke();                            // stroke hides hairline seams
      }
    });
  }

  function drawColorbar(F, width, height) {
    const w = Math.min(220, width * 0.35), h = 12, x0 = width - w - 24, y0 = height - 44;
    ctx.fillStyle = 'rgba(4, 16, 26, 0.7)';
    ctx.fillRect(x0 - 12, y0 - 26, w + 24, h + 46);
    for (let i = 0; i < w; i++) {
      ctx.fillStyle = rgb(F.cmap(i / (w - 1)));
      ctx.fillRect(x0 + i, y0, 1.5, h);
    }
    ctx.fillStyle = '#e8f0f5'; ctx.font = '13px system-ui, sans-serif';
    ctx.fillText(F.label, x0, y0 - 8);
    ctx.textAlign = 'center';
    for (const t of F.ticks) ctx.fillText(String(t), x0 + w * (t - F.min) / (F.max - F.min), y0 + h + 15);
    ctx.textAlign = 'start';
  }

  // drift arrows on a ~44 px screen lattice
  function drawArrows() {
    const { x, y, u, v, tri, c, cellStart } = model;
    const hasIce = new Uint8Array(x.length);   // only nodes with ice, or touching it, get arrows
    for (let e = 0; e < c.length; e++) {
      if (!(c[e] > 0)) continue;
      if (cellStart) hasIce[e] = 1;
      else hasIce[tri[3 * e]] = hasIce[tri[3 * e + 1]] = hasIce[tri[3 * e + 2]] = 1;
    }
    const cell = 44, seen = new Set(), scale = 30 / 0.3; // 0.3 m/s -> 30 px
    ctx.strokeStyle = 'rgba(255, 255, 255, 0.85)'; ctx.lineWidth = 1.3;
    ctx.beginPath();
    for (let i = 0; i < x.length; i++) {
      if (!hasIce[i]) continue;
      const px = sx(x[i]), py = sy(y[i]);
      if (x[i] < vis.x0 || x[i] > vis.x1 || y[i] < vis.y0 || y[i] > vis.y1) continue;
      const key = `${Math.floor(px / cell)},${Math.floor(py / cell)}`;
      if (seen.has(key)) continue;
      seen.add(key);
      const sp = Math.hypot(u[i], v[i]);
      if (sp < 1e-3) continue;
      const L = Math.min(40, sp * scale), dxs = u[i] / sp, dys = -v[i] / sp;
      const ex = px + L * dxs, ey = py + L * dys;
      ctx.moveTo(px, py); ctx.lineTo(ex, ey);
      ctx.moveTo(ex - 5 * dxs + 3 * dys, ey - 5 * dys - 3 * dxs); ctx.lineTo(ex, ey);
      ctx.lineTo(ex - 5 * dxs - 3 * dys, ey - 5 * dys + 3 * dxs);
    }
    ctx.stroke();
  }

  // Each edge once, stroked in chunks: Chrome is very slow at stroking one huge
  // semi-transparent path (≈150 ms for 11k triangles), Safari much less so.
  let edgeCache = { key: '', list: null };
  function uniqueEdges(tri) {
    let hash = 0;                                  // changes whenever the triangles do
    for (let k = 0; k < tri.length; k++) hash = (Math.imul(hash, 31) + tri[k]) | 0;
    const key = `${tri.length}:${hash}`;
    if (edgeCache.key === key) return edgeCache.list;
    const seen = new Set(), list = [];
    for (let k = 0; k < tri.length; k += 3)
      for (let e = 0; e < 3; e++) {
        const a = tri[k + e], b = tri[k + (e + 1) % 3];
        const id = a < b ? a * 1048576 + b : b * 1048576 + a;
        if (!seen.has(id)) { seen.add(id); list.push(a, b); }
      }
    edgeCache = { key, list: Uint32Array.from(list) };
    return edgeCache.list;
  }

  function drawMesh(m) {
    ctx.strokeStyle = C.mesh; ctx.lineWidth = 0.6;
    if (m.cellStart) { drawCells(m); return; }
    const { x, y } = m, E = uniqueEdges(m.tri), CHUNK = 2000;
    for (let k0 = 0; k0 < E.length; k0 += 2 * CHUNK) {
      ctx.beginPath();
      for (let k = k0; k < Math.min(E.length, k0 + 2 * CHUNK); k += 2) {
        const a = E[k], b = E[k + 1];
        if ((x[a] < vis.x0 && x[b] < vis.x0) || (x[a] > vis.x1 && x[b] > vis.x1) ||
          (y[a] < vis.y0 && y[b] < vis.y0) || (y[a] > vis.y1 && y[b] > vis.y1)) continue;
        ctx.moveTo(sx(x[E[k]]), sy(y[E[k]])); ctx.lineTo(sx(x[E[k + 1]]), sy(y[E[k + 1]]));
      }
      ctx.stroke();
    }
  }

  // outlines of the edges' diamonds: in each triangle a line from each corner to the middle; in chunks, as
  // above. On small scales they are so dense that they would hide the colours: thinner lines there
  function drawEdges() {
    const n = model.edges.node.length / 4, CHUNK = 700;
    ctx.strokeStyle = C.mesh; ctx.lineWidth = Math.min(0.6, 0.04 * mesh.h * view.scale);
    for (let e0 = 0; e0 < n; e0 += CHUNK) {
      ctx.beginPath();
      for (let e = e0; e < Math.min(n, e0 + CHUNK); e++) {
        if (edgeOffscreen(model, e)) continue;
        const [a, b, left, right] = edgeCorners(e);
        ctx.moveTo(a[0], a[1]); ctx.lineTo(left[0], left[1]);
        if (right) { ctx.moveTo(b[0], b[1]); ctx.lineTo(right[0], right[1]); }
      }
      ctx.stroke();
    }
  }

  // outlines of the cells, each line once and in chunks, as above
  function drawCells(m) {
    const { cellStart, cellX, cellY, cellSide } = m, n = cellStart.length - 1, CHUNK = 700;
    for (let i0 = 0; i0 < n; i0 += CHUNK) {
      ctx.beginPath();
      for (let i = i0; i < Math.min(n, i0 + CHUNK); i++) {
        if (cellOffscreen(m, i)) continue;
        const k0 = cellStart[i], k1 = cellStart[i + 1];
        for (let k = k0; k < k1; k++) {
          if (!cellSide[k]) continue;
          const q = k + 1 < k1 ? k + 1 : k0;
          ctx.moveTo(sx(cellX[k]), sy(cellY[k])); ctx.lineTo(sx(cellX[q]), sy(cellY[q]));
        }
      }
      ctx.stroke();
    }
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

  // --- zoom and pan --------------------------------------------------------
  let frame = 0;
  const redraw = () => { if (!frame) frame = requestAnimationFrame(() => { frame = 0; draw(); }); };
  const local = e => { const r = canvas.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };

  // zoom by factor f keeping the model point under screen point (px, py) in place
  function zoomAt(px, py, f) {
    const [mx, my] = toModel(px, py);
    user.zoom = Math.max(ZOOM_MIN, Math.min(ZOOM_MAX, user.zoom * f));
    fit();
    const [nx, ny] = toModel(px, py);
    user.center[0] += mx - nx; user.center[1] += my - ny;
    clampCenter(); redraw();
  }
  function panBy(dpx, dpy) {
    user.center[0] -= dpx / view.scale; user.center[1] += dpy / view.scale;
    clampCenter(); redraw();
  }
  // keep the view centre within the map
  function clampCenter() {
    const r = 1.5 * fitR();
    user.center = user.center.map(v => Math.max(-r, Math.min(r, v)));
  }
  function reset() { user.zoom = 1; user.center = [0, 0]; redraw(); }

  canvas.style.touchAction = 'none';
  canvas.addEventListener('wheel', e => {
    e.preventDefault();
    const [px, py] = local(e);
    zoomAt(px, py, Math.exp(-e.deltaY * (e.deltaMode === 1 ? 0.05 : 0.0015)));
  }, { passive: false });

  const pointers = new Map();                  // pointerId -> last [x, y]
  let pinch = 0;                               // distance between two pointers
  canvas.addEventListener('pointerdown', e => {
    canvas.setPointerCapture(e.pointerId);
    pointers.set(e.pointerId, local(e));
    canvas.style.cursor = 'grabbing';
    if (pointers.size === 2) { const [a, b] = [...pointers.values()]; pinch = Math.hypot(a[0] - b[0], a[1] - b[1]); }
  });
  canvas.addEventListener('pointermove', e => {
    if (!pointers.has(e.pointerId)) return;
    const p = local(e), q = pointers.get(e.pointerId);
    pointers.set(e.pointerId, p);
    if (pointers.size === 1) panBy(p[0] - q[0], p[1] - q[1]);
    else if (pointers.size === 2) {
      const [a, b] = [...pointers.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]);
      panBy((p[0] - q[0]) / 2, (p[1] - q[1]) / 2);
      if (pinch > 0) zoomAt((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, d / pinch);
      pinch = d;
    }
  });
  const up = e => {
    pointers.delete(e.pointerId); pinch = 0;
    if (!pointers.size) canvas.style.cursor = '';
  };
  canvas.addEventListener('pointerup', up);
  canvas.addEventListener('pointercancel', up);
  canvas.addEventListener('dblclick', reset);

  return { setData, setModel, draw, layers, view, toModel, reset };
}

const rgb = c => `rgb(${c[0]},${c[1]},${c[2]})`;
const ramp = stops => t => {
  t = Math.max(0, Math.min(1, t));
  for (let k = 1; k < stops.length; k++) {
    const [t1, c1] = stops[k];
    if (t <= t1) {
      const [t0, c0] = stops[k - 1], f = (t - t0) / (t1 - t0);
      return c0.map((v, i) => Math.round(v + f * (c1[i] - v)));
    }
  }
  return stops[stops.length - 1][1];
};
const ICE = ramp([[0, [32, 70, 120]], [0.3, [70, 130, 180]], [0.65, [160, 205, 232]], [1, [250, 252, 255]]]);
// diverging: blue for negative (convergence, compression), red for positive
const DIV = ramp([[0, [40, 80, 190]], [0.35, [110, 160, 230]], [0.5, [235, 235, 235]], [0.65, [240, 150, 110]], [1, [200, 40, 40]]]);
const HOT = ramp([[0, [60, 40, 110]], [0.45, [200, 70, 100]], [0.75, [245, 150, 80]], [1, [255, 235, 150]]]);

// value on triangle e of f, given on the nodes; a cell (nodal scheme) has the value of its node e
const nodeMean = (m, e, f) => {
  if (m.cellStart) return f(e);
  const t = m.tri;
  return (f(t[3 * e]) + f(t[3 * e + 1]) + f(t[3 * e + 2])) / 3;
};
// Fields drawn on triangles or, in the nodal scheme, on the cells of the nodes. Those with
// `of`, the name of their values, are drawn on the edges between the nodes if they belong to them.
// Notation (as in the whole model):
//   c  concentration, 0..1
//   h  effective thickness = ice volume per unit area, m
//   slab thickness (thickness of the ice itself) = h / c
export const FIELDS = {
  effective: { label: 'Effective thickness, m', min: 0, max: 5, ticks: [0, 1, 2, 3, 4, 5], cmap: ICE,
    value: (m, e) => m.h[e] },
  concentration: { label: 'Concentration', min: 0, max: 1, ticks: [0, 0.5, 1], cmap: ICE,
    value: (m, e) => m.c[e] },
  speed: { label: 'Drift speed, m/s', min: 0, max: 0.3, ticks: [0, 0.1, 0.2, 0.3], cmap: HOT,
    value: (m, e) => nodeMean(m, e, i => Math.hypot(m.u[i], m.v[i])) },
  // strain rates and stress, per element, cell or edge (model.fields()); ε̇12 = ½(∂u/∂y + ∂v/∂x)
  divergence: { of: 'div', label: 'Divergence rate, 1/day', min: -0.1, max: 0.1, ticks: [-0.1, 0, 0.1], cmap: DIV,
    value: (m, e) => (m.div ? m.div[e] * 86400 : 0) },
  shear: { of: 'shear', label: 'Shear strain rate, 1/day', min: 0, max: 0.2, ticks: [0, 0.1, 0.2], cmap: HOT,
    value: (m, e) => (m.shear ? m.shear[e] * 86400 : 0) },
  normal: { of: 'sN', label: 'Normal stress σN, kPa (< 0: compression)', min: -100, max: 100, ticks: [-100, 0, 100], cmap: DIV,
    value: (m, e) => (m.sN ? m.sN[e] / 1e3 : 0) },
  damage: { of: 'd', label: 'Damage', min: 0, max: 1, ticks: [0, 0.5, 1], cmap: HOT,
    value: (m, e) => (m.d ? m.d[e] : 0) },
  shearStress: { of: 'tau', label: 'Shear stress τ, kPa', min: 0, max: 100, ticks: [0, 50, 100], cmap: HOT,
    value: (m, e) => (m.tau ? m.tau[e] / 1e3 : 0) },
};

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
