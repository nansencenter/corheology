// The fixed outline of the domain, for the nodal scheme (model/nodal.js).
//
// The outline is the boundary of the initial mesh: straight edges, closed
// (coast) or open (water), between nodes that never move. So the domain, and
// its area, stay the same for the whole run. Outline nodes hold no ice: their
// cells are open water, a strip half a cell wide along every boundary.
//
// Numbering: outline nodes come first, 0 … no − 1, and keep their numbers.
// Interior nodes, which carry the ice, follow: no, no + 1, …

import { CLOSED } from './generate.js';
import { spatialOrder } from './order.js';

// Nodes keep this distance from the coast, in units of the resolution. It
// also keeps triangles along the outline from getting very flat.
export const GAP = 0.3;

// mesh: from generateMesh; h: its resolution, m. Returns
//   no        number of outline nodes
//   order     order[i] is the number in `mesh` of node i of the nodal scheme
//   type      per outline node: CLOSED or OPEN
//   from, to  outline edges, with the domain on their left; edgeType per edge
//   area      area of the domain, m²
//   edge, meets, near: see below
export function createOutline(mesh, h) {
  const { x, y, bnd, tri, edges, edgeType } = mesh;
  const isOutline = Uint8Array.from(bnd);
  for (const i of edges) if (!isOutline[i]) isOutline[i] = CLOSED;

  // outline nodes first; within each group along a space-filling curve
  const { nodes } = spatialOrder(x, y, tri);
  const order = [...nodes.filter(i => isOutline[i]), ...nodes.filter(i => !isOutline[i])];
  const no = isOutline.reduce((s, t) => s + (t ? 1 : 0), 0);
  const number = new Int32Array(order.length);
  order.forEach((old, i) => { number[old] = i; });
  const type = Uint8Array.from({ length: no }, (_, i) => isOutline[order[i]]);

  const ne = edgeType.length;
  const from = new Int32Array(ne), to = new Int32Array(ne);
  for (let k = 0; k < ne; k++) { from[k] = number[edges[2 * k]]; to[k] = number[edges[2 * k + 1]]; }

  let area = 0;
  for (let k = 0; k < tri.length; k += 3) {
    const a = tri[k], b = tri[k + 1], c = tri[k + 2];
    area += ((x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a])) / 2;
  }

  // outline edges by the node they start from (one each, two where the outline
  // touches itself at a node)
  const start = new Int32Array(no + 1), list = new Int32Array(ne);
  for (let k = 0; k < ne; k++) start[from[k] + 1]++;
  for (let i = 0; i < no; i++) start[i + 1] += start[i];
  const fill = start.slice(0, no);
  for (let k = 0; k < ne; k++) list[fill[from[k]]++] = k;

  // index of the outline edge a -> b, or −1
  function edge(a, b) {
    if (a >= no || b >= no) return -1;
    for (let q = start[a]; q < start[a + 1]; q++) if (to[list[q]] === b) return list[q];
    return -1;
  }

  // Edges in square bins of size h, each in all bins within `gap` of it, so
  // that a point needs to look only into its own bin.
  const gap = GAP * h;
  const ex = Float64Array.from({ length: no }, (_, i) => x[order[i]]);
  const ey = Float64Array.from({ length: no }, (_, i) => y[order[i]]);
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (let i = 0; i < no; i++) {
    x0 = Math.min(x0, ex[i]); x1 = Math.max(x1, ex[i]); y0 = Math.min(y0, ey[i]); y1 = Math.max(y1, ey[i]);
  }
  x0 -= h; y0 -= h;
  const nx = Math.ceil((x1 - x0) / h) + 1, ny = Math.ceil((y1 - y0) / h) + 1;
  const bins = new Array(nx * ny);                     // undefined where there is no outline
  const col = X => Math.max(0, Math.min(nx - 1, Math.floor((X - x0) / h)));
  const row = Y => Math.max(0, Math.min(ny - 1, Math.floor((Y - y0) / h)));
  for (let k = 0; k < ne; k++) {
    const a = from[k], b = to[k];
    const i0 = col(Math.min(ex[a], ex[b]) - gap), i1 = col(Math.max(ex[a], ex[b]) + gap);
    const j0 = row(Math.min(ey[a], ey[b]) - gap), j1 = row(Math.max(ey[a], ey[b]) + gap);
    for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) (bins[j * nx + i] ??= []).push(k);
  }

  // squared distance from point (X, Y) to outline edge k
  function dist2(k, X, Y) {
    const a = from[k], b = to[k], dx = ex[b] - ex[a], dy = ey[b] - ey[a];
    const t = Math.max(0, Math.min(1, ((X - ex[a]) * dx + (Y - ey[a]) * dy) / (dx * dx + dy * dy)));
    return (ex[a] + t * dx - X) ** 2 + (ey[a] + t * dy - Y) ** 2;
  }

  // does the move (X0, Y0) -> (X1, Y1) cross outline edge k?
  function crosses(k, X0, Y0, X1, Y1) {
    const a = from[k], b = to[k];
    const side = (px, py, qx, qy, rx, ry) => (qx - px) * (ry - py) - (qy - py) * (rx - px);
    return side(ex[a], ey[a], ex[b], ey[b], X0, Y0) > 0 !== side(ex[a], ey[a], ex[b], ey[b], X1, Y1) > 0
      && side(X0, Y0, X1, Y1, ex[a], ey[a]) > 0 !== side(X0, Y0, X1, Y1, ex[b], ey[b]) > 0;
  }

  // What does a node meet that moves from (X0, Y0) to (X1, Y1)? The type of the
  // outline edge that it crosses, or comes closer to than `gap`; 0 if none.
  // A node that is already close may move along the outline or away from it.
  function meets(X0, Y0, X1, Y1) {
    const i0 = col(Math.min(X0, X1)), i1 = col(Math.max(X0, X1));
    const j0 = row(Math.min(Y0, Y1)), j1 = row(Math.max(Y0, Y1));
    let before = Infinity, after = Infinity, met = 0;    // squared distance to the nearest edge
    for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) {
      const bin = bins[j * nx + i];
      if (!bin) continue;
      for (const k of bin) {
        before = Math.min(before, dist2(k, X0, Y0));
        const d = crosses(k, X0, Y0, X1, Y1) ? 0 : dist2(k, X1, Y1);
        if (d > after || (d === after && met === CLOSED)) continue;   // crosses both types: the coast stops it
        after = d; met = edgeType[k];
      }
    }
    return after === 0 || (after < gap * gap && after < before * (1 - 1e-9)) ? met : 0;
  }

  // is point (X, Y) closer than `gap` to the outline?
  function near(X, Y) {
    const bin = bins[row(Y) * nx + col(X)];
    return !!bin && bin.some(k => dist2(k, X, Y) < gap * gap);
  }

  return { no, order, type, from, to, edgeType, area, h, gap, edge, meets, near };
}
