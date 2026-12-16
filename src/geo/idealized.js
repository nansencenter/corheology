// Idealised setups: a model domain and initial ice without satellite data.
//
// Funnel (y up on the map, centred on the North Pole of the map projection,
// so the Coriolis parameter is close to its polar value):
//
//            top width, open
//        ┌──────────────────┐   ─┐
//         \                /     │
//          \     ice      /      │ height − nose length
//           \            /       │
//            ┌──────────┐       ─┤
//            │   nose   │        │ nose length
//            └──────────┘       ─┘
//          nose width, open
//
// The sloping walls and the sides of the nose are closed (like land); the top
// and the end of the nose are open: ice that crosses them leaves the domain.
// The domain has the same form as buildDomain's (geo/domain.js) for the mesh
// generator; its outline keeps its corners (sharp).

export const FUNNEL_DEFAULTS = {
  topWidth: 400e3, height: 500e3, noseLength: 100e3, noseWidth: 100e3,   // m
  conc: 1, thick: 1, iceDepth: 400e3,     // ice: concentration, slab thickness (m), from the top down to (m)
};

export function buildFunnel(opts = {}) {
  const o = { ...FUNNEL_DEFAULTS, ...opts };
  const { topWidth: W, height: H, noseLength: L, noseWidth: w } = o;
  if (!(W > 0 && H > L && L >= 0 && w > 0 && w <= W)) throw new Error('funnel: impossible dimensions');
  const yt = H / 2, yb = -H / 2, yn = yb + L;
  // counter-clockwise, domain on the left; type[i] is the segment pts[i] -> pts[i + 1]
  const pts = [[-w / 2, yb], [w / 2, yb], [w / 2, yn], [W / 2, yt], [-W / 2, yt], [-w / 2, yn]];
  const type = ['open', 'closed', 'closed', 'open', 'closed', 'closed'];
  if (L === 0) { pts.splice(5, 1); pts.splice(2, 1); type.splice(5, 1); type.splice(1, 1); }
  const len = { closed: 0, open: 0 };
  pts.forEach((p, i) => { const q = pts[(i + 1) % pts.length]; len[type[i]] += Math.hypot(q[0] - p[0], q[1] - p[1]); });
  const area = (W + w) / 2 * (H - L) + w * L;
  const ice = iceArea(o);
  return {
    kind: 'funnel', opts: o,
    rings: [{ pts, type, sharp: true }],
    extent: { x0: -W / 2, x1: W / 2, y0: yb, y1: yt },
    stats: { areaKm2: area / 1e6, iceAreaKm2: ice / 1e6, closedKm: len.closed / 1e3, openKm: len.open / 1e3, rings: 1 },
  };
}

// half-width of the funnel at height y
function halfWidth(o, y) {
  const { topWidth: W, height: H, noseLength: L, noseWidth: w } = o;
  const yn = -H / 2 + L;
  if (y <= yn) return w / 2;
  return w / 2 + (W - w) / 2 * (y - yn) / (H - L);
}

// area of the funnel from the top down to iceDepth, m²
function iceArea(o) {
  const yt = o.height / 2, y0 = Math.max(-o.height / 2, yt - o.iceDepth), N = 1000;
  let a = 0;
  for (let k = 0; k < N; k++) a += 2 * halfWidth(o, y0 + (k + 0.5) * (yt - y0) / N) * (yt - y0) / N;
  return a;
}

// Initial ice: concentration conc and slab thickness thick in triangles whose
// centre lies within iceDepth of the top; open water below.
export function funnelIce(mesh, domain) {
  const o = domain.opts, { y, tri } = mesh, ne = tri.length / 3;
  const c = new Float64Array(ne), h = new Float64Array(ne), yIce = o.height / 2 - o.iceDepth;
  for (let e = 0; e < ne; e++) {
    const yc = (y[tri[3 * e]] + y[tri[3 * e + 1]] + y[tri[3 * e + 2]]) / 3;
    if (yc < yIce || !(o.conc > 0)) continue;
    c[e] = Math.min(1, o.conc);
    h[e] = c[e] * o.thick;
  }
  return { c, h };
}
