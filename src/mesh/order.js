// Spatial ordering of nodes and triangles, for speed only (results do not
// depend on it). Nodes are numbered along a Hilbert curve, and triangles
// along the same curve by their centres, so that elements next to each other
// in memory are next to each other on the map. The element loops then find
// the node values they need in the CPU cache instead of all over memory.

const BITS = 15;                       // 32768 cells across the mesh
const SIDE = 1 << BITS;

// Hilbert-curve index of cell (x, y), 0 <= x, y < SIDE.
function hilbert(x, y) {
  let d = 0;
  for (let s = SIDE >> 1; s > 0; s >>= 1) {
    const rx = (x & s) > 0 ? 1 : 0, ry = (y & s) > 0 ? 1 : 0;
    d += s * s * ((3 * rx) ^ ry);
    if (ry === 0) {                    // rotate the quadrant
      if (rx === 1) { x = s - 1 - x; y = s - 1 - y; }
      const t = x; x = y; y = t;
    }
  }
  return d;
}

// Order of n points along the curve: an Int32Array of indices. Keys and
// indices are packed into one float (key × 2^22 + index, < 2^52) and sorted
// natively, which is much faster than sorting with a comparator.
function curveOrder(n, px, py, box) {
  const [x0, y0, size] = box;
  const k = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const cx = Math.min(SIDE - 1, Math.floor((px(i) - x0) / size * SIDE));
    const cy = Math.min(SIDE - 1, Math.floor((py(i) - y0) / size * SIDE));
    k[i] = hilbert(cx, cy) * 4194304 + i;
  }
  k.sort();
  const order = new Int32Array(n);
  for (let i = 0; i < n; i++) order[i] = k[i] % 4194304;
  return order;
}

// New numbering for a mesh. Returns { nodes, elems }: nodes[i] is the old
// index of the node that becomes node i, likewise elems for triangles.
export function spatialOrder(x, y, tri) {
  const nn = x.length, ne = tri.length / 3;
  if (nn >= 4194304 || ne >= 4194304) throw new Error('mesh too large for spatialOrder');
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (let i = 0; i < nn; i++) {
    if (x[i] < x0) x0 = x[i]; if (x[i] > x1) x1 = x[i];
    if (y[i] < y0) y0 = y[i]; if (y[i] > y1) y1 = y[i];
  }
  const box = [x0, y0, Math.max(x1 - x0, y1 - y0) * (1 + 1e-9) || 1];
  const nodes = curveOrder(nn, i => x[i], i => y[i], box);
  const elems = curveOrder(ne,
    e => (x[tri[3 * e]] + x[tri[3 * e + 1]] + x[tri[3 * e + 2]]) / 3,
    e => (y[tri[3 * e]] + y[tri[3 * e + 1]] + y[tri[3 * e + 2]]) / 3, box);
  return { nodes, elems };
}

// Apply a numbering in place. nodeArrays: per-node typed arrays; elemArrays:
// per-triangle typed arrays (one value per triangle); tri is renumbered and
// reordered (orientation of each triangle is kept).
export function applyOrder({ nodes, elems }, tri, nodeArrays, elemArrays) {
  const nn = nodes.length, ne = elems.length;
  const tmp = new Float64Array(Math.max(nn, ne));
  const permute = (arr, order, n) => {
    for (let i = 0; i < n; i++) tmp[i] = arr[order[i]];
    for (let i = 0; i < n; i++) arr[i] = tmp[i];
  };
  for (const a of nodeArrays) permute(a, nodes, nn);
  for (const a of elemArrays) permute(a, elems, ne);
  const inv = new Int32Array(nn);
  for (let i = 0; i < nn; i++) inv[nodes[i]] = i;
  const old = tri.slice();
  for (let e = 0; e < ne; e++) {
    const o = 3 * elems[e];
    tri[3 * e] = inv[old[o]]; tri[3 * e + 1] = inv[old[o + 1]]; tri[3 * e + 2] = inv[old[o + 2]];
  }
}
