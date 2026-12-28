// Local changes to a triangulation, for the nodal scheme (mesh/voronoi.js).
//
// From one time step to the next, hardly any edge between the nodes changes: at
// 20 km, about 25 of 100,000. So the triangulation is kept, and changed only
// where that is needed. The result is the same as that of a new triangulation:
//
//   nodes move        As long as no triangle turns over, the triangles still fill
//                     the domain without overlap, because its outline does not
//                     move. Edges that are no longer Delaunay are flipped. This
//                     happens wherever nodes slide past each other.
//   a node is added   in the middle of an edge: its two triangles become four
//   a node is         its edges are flipped until three are left; then the three
//   removed           triangles around it become one
//
// Triangles are stored as half-edges, as in Delaunator. Triangle t has the
// half-edges 3t, 3t + 1 and 3t + 2, counter-clockwise; half-edge e runs from node
// tri[e] to node tri[next(e)]. twin[e] is the half-edge on the other side of the
// same edge, or −1 if there is no triangle (on the outline).

export const next = e => (e % 3 === 2 ? e - 2 : e + 1);
export const prev = e => (e % 3 === 0 ? e + 2 : e - 1);

function link(twin, a, b) { twin[a] = b; if (b >= 0) twin[b] = a; }

// Twice the area of triangle a b c; negative if its corners are clockwise
const area2 = (x, y, a, b, c) => (x[b] - x[a]) * (y[c] - y[a]) - (x[c] - x[a]) * (y[b] - y[a]);

// Swap the diagonal of the two triangles at half-edge a and its twin b. Then a,
// next(a), b and next(b) are the four sides around the new diagonal.
export function flip(tri, twin, a) {
  const b = twin[a], ar = prev(a), bl = prev(b), outerA = twin[bl], outerB = twin[ar];
  tri[a] = tri[bl]; tri[b] = tri[ar];
  link(twin, a, outerA); link(twin, b, outerB); link(twin, ar, bl);
}

// Flip edges until all are Delaunay (Lawson, 1977, in: Mathematical Software III,
// 161–194): the two angles that face an edge add up to at most 180°, that is, the
// sum of their cotangents is ≥ 0. Edges without a twin stay.
export function makeDelaunay(x, y, tri, twin) {
  // must edge p q be flipped, which faces node r in one triangle and s in the other?
  const bad = a => {
    const b = twin[a];
    if (b < 0) return false;
    const p = tri[a], q = tri[b], r = tri[prev(a)], s = tri[prev(b)];
    const prx = x[p] - x[r], pry = y[p] - y[r], qrx = x[q] - x[r], qry = y[q] - y[r];
    const psx = x[p] - x[s], psy = y[p] - y[s], qsx = x[q] - x[s], qsy = y[q] - y[s];
    const R = prx * qry - pry * qrx, S = qsx * psy - qsy * psx;   // 2 × the areas of the triangles
    // cot r + cot s, times R S: without a division, flat triangles do no harm
    return (prx * qrx + pry * qry) * S + (psx * qsx + psy * qsy) * R < -1e-9 * R * S;
  };
  const todo = [];
  for (let e = 0; e < tri.length; e++) if (twin[e] > e && bad(e)) todo.push(e);
  // the limit is for safety only: rounding errors must never keep this going for ever
  for (let most = 10 * tri.length; todo.length && most > 0; most--) {
    const a = todo.pop(), b = twin[a];
    if (!bad(a)) continue;
    flip(tri, twin, a);
    todo.push(a, next(a), b, next(b));
  }
}

// The triangulation { tri, twin } after its nodes have moved to (x, y); null if a
// triangle has turned over, because they have moved too far.
export function moveNodes({ tri, twin }, x, y) {
  for (let e = 0; e < tri.length; e += 3) if (!(area2(x, y, tri[e], tri[e + 1], tri[e + 2]) > 0)) return null;
  tri = tri.slice(); twin = twin.slice();
  makeDelaunay(x, y, tri, twin);
  return { tri, twin };
}

// Take nodes out of the triangulation { tri, twin }, and put in new ones.
//   x, y     the nodes as they are
//   number   per node: its new number; −1 to take it out (never an outline node)
//   split    half-edges that get a new node in the middle: not two of the same
//            triangle, and not in a triangle next to a node that is taken out.
//            The new nodes are numbered after the others, in this order
// Some edges of the result are not Delaunay; moveNodes flips them. Null if a node
// cannot be taken out because of rounding errors.
export function changeNodes({ tri, twin }, x, y, number, split = []) {
  const n = number.length, T = new Uint32Array(tri.length + 6 * split.length), H = new Int32Array(T.length);
  T.set(tri); H.set(twin);
  let end = tri.length;                                    // half-edges in use
  const at = new Int32Array(n + split.length);             // a half-edge that starts at each node
  for (let e = 0; e < end; e++) at[T[e]] = e;
  // write a triangle, from half-edge e on: its nodes and the twins of its half-edges
  const put = (e, nodes, twins) => nodes.forEach((i, k) => { T[e + k] = i; at[i] = e + k; link(H, e + k, twins[k]); });

  split.forEach((e, k) => {
    // triangles a b c and b a d become a p c, p b c, b p d and p a d
    const o = H[e], p = n + k, a = T[e], b = T[o], c = T[prev(e)], d = T[prev(o)];
    const bc = H[next(e)], ca = H[prev(e)], ad = H[next(o)], db = H[prev(o)];
    const t = e - e % 3, u = o - o % 3, v = end, w = end + 3;
    end += 6;
    put(t, [a, p, c], [w, v + 2, ca]);
    put(v, [p, b, c], [u, bc, t + 1]);
    put(u, [b, p, d], [v, w + 2, db]);
    put(w, [p, a, d], [t, ad, u + 1]);
  });

  const around = r => {                                    // the half-edges that start at r, counter-clockwise
    const star = [];
    let e = at[r];
    do { star.push(e); e = H[prev(e)]; } while (e !== at[r]);
    return star;
  };
  for (let r = 0; r < n; r++) {
    if (number[r] >= 0) continue;
    let star = around(r);
    while (star.length > 3) {
      // Of three neighbours a, b, c in a row, cut off b: flip edge r b to a c. There
      // always are three where b is a true corner, and r stays on the inner side of
      // a c or lies on it (1 m²: more than rounding errors)
      const f = star.find(e => {
        const a = T[prev(H[e])], b = T[next(e)], c = T[prev(e)];
        return area2(x, y, a, b, c) > 1 && area2(x, y, r, a, c) > -1;
      }), g = H[f];
      if (f === undefined) return null;
      flip(T, H, f);
      for (const h of [f, next(f), prev(f), g, next(g), prev(g)]) at[T[h]] = h;
      star = around(r);
    }
    // triangles r a b, r b c and r c a become a b c; the last triangles fill the gaps
    const [t, ...gaps] = star.map(e => e - e % 3).sort((p, q) => p - q);
    put(t, star.map(e => T[next(e)]), star.map(e => H[next(e)]));
    for (const gap of gaps.reverse()) {
      end -= 3;
      if (gap !== end) put(gap, T.slice(end, end + 3), H.slice(end, end + 3));
    }
  }

  const stay = number.reduce((sum, i) => sum + (i >= 0 ? 1 : 0), 0);
  return { tri: T.slice(0, end).map(i => (i < n ? number[i] : stay + i - n)), twin: H.slice(0, end) };
}
