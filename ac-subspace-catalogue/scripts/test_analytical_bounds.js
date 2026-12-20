/* node scripts/test_analytical_bounds.js */
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const katex = require('../vendor/katex/katex.min.js');
const {series, best, lowerSeries} = require('../analytical-bounds.js');
const {entries, proofs} = require('../data/catalogue.json');

const browser = {window: {}};
vm.runInNewContext(fs.readFileSync(require.resolve('../analytical-bounds.js'), 'utf8'), browser);
for (const c of lowerSeries) {
  katex.renderToString(c.formula, {throwOnError: true});
  assert.ok(proofs.some(p => p.id === c.proofId));
  for (const e of entries) assert.ok((c.lower(e.n, e.t) ?? 0) <= e.lower, e.id+' '+c.id);
  for (let n = 1; n <= 100; ++n) for (let t = 1; t <= Math.min(13, n); ++t)
    assert.ok((c.lower(n, t) ?? 0) <= best(n, t), c.id+' at '+n+','+t);
}
const molien = lowerSeries.find(c => c.id === 'molien');
for (const [n,t,k] of [[32,3,2],[40,3,2],[31,2,null],[42,5,1],[42,6,null]])
  assert.equal(molien.lower(n,t), k);
const bounds = Object.fromEntries(series.map(b => [b.id, b.upper]));
assert.equal(Object.keys(bounds).length, series.length);
for (const {id, label, formula, proofId} of series) {
  assert.ok(label && formula && proofs.some(p => p.id === proofId), id);
  katex.renderToString(formula, {throwOnError: true});
}
for (const args of [[0, 0], [1, 0], [2, 3], [2, -1], [1.5, 1], [6, 2.5], [Infinity, 1], [8, NaN]]) {
  assert.equal(best(...args), null);
  for (const {upper} of series) assert.equal(upper(...args), null);
}

// Independently count the rectangular tensors for every permitted shift h.
function rectangular(n, t) {
  let cap = n + 1;
  for (let h = 0; h <= t; h++) {
    let count = 0;
    for (let twiceSpin = h; twiceSpin <= t; twiceSpin += 2) count += twiceSpin + 1;
    cap = Math.min(cap, Math.floor((n - h + 1) / count));
  }
  return cap;
}

assert.equal(entries.length, 332);
let sharper = 0;
for (const e of entries) {
  const {n, t, piCodeBound, generalBound} = e;
  const expected = {
    schmidt: piCodeBound.singletonUpper,
    gram: Math.floor((n + 1) / (Math.floor(t / 2) + 1) ** 2),
    packing: generalBound.packingUpper,
    saturation: generalBound.upper,
    casimir: piCodeBound.casimirUpper,
    'first-order': e.firstOrderInertiaUpper,
    inertia: e.ancillaInertiaUpper,
    'spin-2': e.spin2InertiaUpper,
    'spin-5-2': e.thirdOrderSpin5HalfInertiaUpper,
    'spin-3': e.spin3InertiaUpper,
    'spin-3-quartic': e.fourthOrderSpin3InertiaUpper,
    'spin-9-2': e.spin9HalfInertiaUpper,
    complement: Number.isInteger(Math.sqrt(n - 1)) && n >= 5 && Math.sqrt(n - 1) <= Math.floor(t / 2) + 1 ? 0 : null,
    'odd-complement': n >= 5 && n % 2 && n <= 2 * t + 1 ? 0 : null
  };
  assert.equal(expected.packing, rectangular(n, t), e.id);
  for (const {id, upper} of series) assert.equal(upper(n, t), expected[id], e.id + ' ' + id);
  const cap = Math.min(...Object.values(expected).filter(x => x !== null));
  assert.equal(best(n, t), cap, e.id);
  assert.equal(browser.window.ACBounds.best(n, t), cap, e.id);
  assert.ok(e.lower <= e.upper && e.upper <= cap, e.id);
  if (t === 1) assert.equal(cap, e.upper, e.id);
  if (e.upper < cap) sharper++;
}

// Outside the table, check exceptional roots, thresholds and nesting.
assert.equal(bounds.casimir(41, 5), 41);
assert.equal(bounds.casimir(42, 5), null);
assert.equal(bounds.saturation(78, 3), 13); // L=55
assert.equal(bounds.saturation(20, 7), 0);  // L=18 is a root, but L=8 is required
assert.equal(bounds.saturation(12, 5), 1);
assert.equal(bounds.saturation(26, 4), 2);
assert.equal(bounds.saturation(2 * 11 ** 2 - 1, 20), 2); // L=N-1
assert.equal(bounds.complement(122, 19), null);
assert.equal(bounds.complement(122, 20), 0);
for (let n = 1; n <= 150; n++) {
  for (let t = 1; t <= n; t++) {
    assert.equal(bounds.packing(n, t), rectangular(n, t));
    assert.ok(bounds.saturation(n, t) <= bounds.packing(n, t));
  }
}
console.log(series.length + ' bounds checked across ' + entries.length + ' entries. ' +
  sharper + ' entries have stronger individual certificates.');
