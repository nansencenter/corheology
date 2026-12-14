// Gridded sea-ice thickness (from tools/sit_to_json.mjs), same grid layout as
// the SIC files. values: Float32Array in metres, NaN where there is no data.

export function makeThickness(json) {
  const bytes = Uint8Array.from(atob(json.sit), ch => ch.charCodeAt(0));
  const raw = new Uint16Array(bytes.buffer);
  if (raw.length !== json.nx * json.ny) throw new Error('SIT grid size mismatch');
  const values = Float32Array.from(raw, v => (v === json.nodata ? NaN : v / 1000));
  return { ...json, values };
}

export async function loadThickness(url) {
  const res = await fetch(url);
  if (!res.ok) throw new Error(`${url}: ${res.status}`);
  return makeThickness(await res.json());
}
