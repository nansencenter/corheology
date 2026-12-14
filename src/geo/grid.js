// Regular grid of sea-ice concentration on the EASE2 north polar
// Lambert azimuthal equal-area projection (lat_0 = 90, lon_0 = 0).
// Model coordinates are the projection's x, y in metres; +x points to 90°E,
// −y points to 0° (Greenwich).

export const LAND = 255;
const R = 6371007.2; // authalic sphere radius, m (good to a few km here)

export function makeGrid(json) {
  const { nx, ny, dx, x0, y0 } = json;
  const sic = Uint8Array.from(atob(json.sic), c => c.charCodeAt(0));
  if (sic.length !== nx * ny) throw new Error('SIC grid size mismatch');
  return {
    ...json, sic,
    x: i => x0 + i * dx,        // cell centre x of column i
    y: j => y0 - j * dx,        // cell centre y of row j (rows go north to south)
    // cell (fractional) indices of a point
    ij: (x, y) => [(x - x0) / dx, (y0 - y) / dx],
  };
}

export async function loadGrid(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`${url}: ${res.status}`);
  return makeGrid(await res.json());
}

// Spherical LAEA, north polar aspect.
export function toLatLon(x, y) {
  const rho = Math.hypot(x, y);
  const lat = 90 - (2 * Math.asin(Math.min(1, rho / (2 * R))) * 180) / Math.PI;
  const lon = (Math.atan2(x, -y) * 180) / Math.PI;
  return [lat, lon];
}

export function fromLatLon(lat, lon) {
  const rho = 2 * R * Math.sin(((90 - lat) * Math.PI) / 360);
  const l = (lon * Math.PI) / 180;
  return [rho * Math.sin(l), -rho * Math.cos(l)];
}
