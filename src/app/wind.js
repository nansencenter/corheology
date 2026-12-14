// Wind control: an arrow on a dial. The arrow points where the wind blows
// towards, in map directions (up = towards Bering Strait, as on the map), and
// its length is the wind speed. Drag the arrow's nose (or click anywhere on
// the dial) to set direction and speed; arrow keys also work when focused.
//
// createWindControl(element, { max, onChange }) returns { set(speed, dir) }.
// onChange(speed m/s, dir ° clockwise from up) is called while dragging.

const NS = 'http://www.w3.org/2000/svg';

export function createWindControl(el, { max = 30, onChange }) {
  const S = 132, C = S / 2, R = 54;               // size, centre, radius of the max-speed ring (px)
  let speed = 0, dir = 0;

  const svg = document.createElementNS(NS, 'svg');
  svg.setAttribute('viewBox', `0 0 ${S} ${S}`);
  svg.setAttribute('width', S); svg.setAttribute('height', S);
  svg.setAttribute('tabindex', '0');
  svg.setAttribute('role', 'slider');
  svg.setAttribute('aria-label', 'Wind direction and speed');
  const add = (tag, attrs, parent = svg) => {
    const n = document.createElementNS(NS, tag);
    for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, v);
    parent.appendChild(n);
    return n;
  };
  // rings every 10 m/s, compass ticks every 30°, longitude labels as on the map
  for (let v = 10; v <= max; v += 10)
    add('circle', { cx: C, cy: C, r: R * v / max, class: v === max ? 'ring outer' : 'ring' });
  for (let a = 0; a < 360; a += 30) {
    const t = a * Math.PI / 180, r0 = R + 2, r1 = R + (a % 90 ? 5 : 8);
    add('line', { x1: C + r0 * Math.sin(t), y1: C - r0 * Math.cos(t), x2: C + r1 * Math.sin(t), y2: C - r1 * Math.cos(t), class: 'tick' });
  }
  const label = (text, x, y) => { const n = add('text', { x, y, class: 'compass' }); n.textContent = text; };
  label('180°', C, 7); label('0°', C, S - 1); label('90°E', S - 1, C + 3); label('90°W', 1, C + 3);
  const shaft = add('line', { x1: C, y1: C, x2: C, y2: C, class: 'shaft' });
  const head = add('path', { class: 'head' });
  const nose = add('circle', { r: 7, class: 'nose' });
  add('circle', { cx: C, cy: C, r: 2.5, class: 'hub' });

  const readout = document.createElement('div');
  readout.className = 'wind-readout';
  el.append(svg, readout);

  function draw() {
    const t = dir * Math.PI / 180, L = R * Math.min(speed, max) / max;
    const ux = Math.sin(t), uy = -Math.cos(t), ex = C + L * ux, ey = C + L * uy;
    shaft.setAttribute('x2', ex); shaft.setAttribute('y2', ey);
    const hl = Math.min(10, L), hw = Math.min(5, L / 2);   // arrow head, shrinks for light wind
    head.setAttribute('d', L > 0.5
      ? `M${ex},${ey} L${ex - hl * ux + hw * uy},${ey - hl * uy - hw * ux} L${ex - hl * ux - hw * uy},${ey - hl * uy + hw * ux} Z`
      : '');
    nose.setAttribute('cx', ex); nose.setAttribute('cy', ey);
    readout.innerHTML = `<b>Wind ${speed.toFixed(1)} m/s</b><span>towards ${dir.toFixed(0)}° on the map</span>`
      + '<span class="hint">Drag the arrow to change</span>';
    svg.setAttribute('aria-valuetext', `${speed.toFixed(1)} metres per second towards ${dir.toFixed(0)} degrees`);
  }

  function set(s, d) {
    speed = Math.max(0, Math.min(max, s));
    dir = ((d % 360) + 360) % 360;
    draw();
  }

  function fromPointer(e) {
    const r = svg.getBoundingClientRect();
    const x = (e.clientX - r.left) * S / r.width - C, y = (e.clientY - r.top) * S / r.height - C;
    const s = Math.round(2 * Math.min(max, Math.hypot(x, y) / R * max)) / 2;   // 0.5 m/s steps
    const d = Math.round(Math.atan2(x, -y) * 180 / Math.PI);                   // 1° steps
    set(s, s > 0 ? d : dir);
    onChange(speed, dir);
  }

  let dragging = false;
  svg.addEventListener('pointerdown', e => {
    dragging = true; svg.setPointerCapture(e.pointerId); svg.classList.add('dragging');
    fromPointer(e);
  });
  svg.addEventListener('pointermove', e => { if (dragging) fromPointer(e); });
  const end = () => { dragging = false; svg.classList.remove('dragging'); };
  svg.addEventListener('pointerup', end);
  svg.addEventListener('pointercancel', end);
  svg.addEventListener('keydown', e => {
    const k = { ArrowLeft: [0, -5], ArrowRight: [0, 5], ArrowUp: [1, 0], ArrowDown: [-1, 0] }[e.key];
    if (!k) return;
    e.preventDefault();
    set(speed + k[0], dir + k[1]);
    onChange(speed, dir);
  });

  draw();
  return { set };
}
