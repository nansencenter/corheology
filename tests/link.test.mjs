// Settings in the page address (src/app/link.js), with a minimal stand-in
// for the page's inputs. Run with: node --test tests/
import { test } from 'node:test';
import assert from 'node:assert/strict';

const input = (id, value, extra = {}) => ({ id, type: 'number', value: String(value), defaultValue: String(value),
  min: '', max: '', dataset: {}, tagName: 'INPUT', ...extra });
const els = [
  input('wind-speed', 4, { min: '0', max: '30' }),
  input('resolution', 20, { min: '10', max: '200' }),
  input('threads', 2),
  { id: 'remesh-on', type: 'checkbox', checked: true, defaultChecked: true, dataset: {}, tagName: 'INPUT' },
  { id: 'field', tagName: 'SELECT', value: 'damage', dataset: {},
    options: [{ value: 'effective', defaultSelected: false }, { value: 'damage', defaultSelected: true }] },
  { id: 'rheology', tagName: 'SELECT', value: 'bbm', dataset: {}, options: [{ value: 'freedrift' }, { value: 'bbm' }] },
  input('rp-heal', 5, { dataset: { param: 'heal' } }),
];
globalThis.document = { querySelectorAll: () => els };
globalThis.location = { origin: 'https://example.org', pathname: '/corheology/', hash: '' };
const { captureDefaults, readLink, applyInputs, makeLink } = await import('../src/app/link.js');
const bbm = { id: 'bbm', params: { heal: { value: 5 }, nsub: { value: 200 } } };

test('link: only settings that differ from the defaults, and back again', () => {
  const defaults = captureDefaults({ rheology: 'bbm' });
  assert.equal(makeLink(defaults, bbm, {}), 'https://example.org/corheology/');
  els[0].value = '8'; els[3].checked = false; els[4].value = 'effective'; els[2].value = '7';
  const url = makeLink(defaults, bbm, { heal: 15, nsub: 200 });
  assert.equal(url, 'https://example.org/corheology/#heal=15&wind-speed=8&remesh-on=0&field=effective');
  // a fresh page opens the link
  els[0].value = '4'; els[3].checked = true; els[4].value = 'damage';
  const l = readLink(new URL(url).hash + '&run');
  assert.deepEqual(l.params, { heal: 15 });
  assert.equal(l.run, true);
  assert.deepEqual(applyInputs(l.inputs).sort(), ['field', 'remesh-on', 'wind-speed']);
  assert.equal(els[0].value, '8'); assert.equal(els[3].checked, false); assert.equal(els[4].value, 'effective');
});

test('link: unknown keys and bad values are ignored, numbers kept in range', () => {
  const l = readLink('#wind-speed=99&resolution=abc&field=nope&remesh-on=yes&threads=9&rheology=bbm&foo=bar');
  assert.equal(l.rheology, 'bbm');
  assert.deepEqual(l.params, {});            // foo=bar is not a number
  assert.ok(!('threads' in l.inputs), 'threads depend on the computer');
  assert.deepEqual(applyInputs(l.inputs), ['wind-speed']);
  assert.equal(els[0].value, '30');
  assert.equal(readLink('#run').run, true);
});
