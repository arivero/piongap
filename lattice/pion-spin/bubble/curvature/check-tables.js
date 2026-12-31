// Check the published excerpts, never the missing samples or refits.
'use strict';
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');

function read(name) {
  return fs.readFileSync(path.join(__dirname, 'results', name), 'utf8').trimEnd().split('\n');
}
function table(name) {
  const [header, ...lines] = read(name).map(line => line.split('\t'));
  const entries = new Map();
  for (const [key, ...fields] of lines) {
    assert.equal(fields.length, header.length - 1, name);
    assert.ok(!entries.has(key), 'duplicate row ' + key);
    const values = fields.map(Number);
    assert.ok(values.every(Number.isFinite), name + ': ' + key);
    entries.set(key, Object.fromEntries(header.slice(1).map((tag, i) => [tag, values[i]])));
  }
  return entries;
}
function same(x, y, label) {
  assert.ok(Math.abs(x - y) < 1e-12 * Math.max(1, Math.abs(x), Math.abs(y)), label);
}

const completed = new Map();
for (const line of read('completion.txt')) {
  const words = line.split(' ');
  if (words[0] === 'selection') {
    assert.equal(words[2], 'accepted');
    assert.ok(!completed.has(words[1]));
    completed.set(words[1], {rows: 4 * Number(words[7]), done: false});
  } else if (words[0] === 'completed') {
    completed.get(words[1]).done = true;
  }
}
assert.equal(completed.size, 4);
assert.ok([...completed.values()].every(row => row.done));
assert.equal([...completed.values()].reduce((s, row) => s + row.rows, 0), 278528);
for (const [tag, info] of table('fit-info.tsv')) {
  assert.equal(info.rows, completed.get(tag).rows);
  assert.ok(info.max_fft_error < 1e-8 && info.max_norm_error < 1e-8);
  const gates = table(tag + '-gates-excerpt.tsv');
  assert.ok(gates.get('Kish').value >= 0.5 && gates.get('MaxWeight').value <= 0.02);
}

const coarse = table('z4x4-summary-excerpt.tsv');
const fine = table('z4x8-summary-excerpt.tsv');
const contrast = table('z4x8-minus-z4x4.tsv');
assert.equal(contrast.size, 25);
let overlap = 0;
console.log('quantity   change / standard error at blocks 128, 256, 512');
for (const [key, c] of contrast) {
  same(c.diff, c.first - c.second, key);
  const f = fine.get(key), b = coarse.get(key);
  if (!f || !b) continue;
  overlap++;
  same(c.first, f.value, key);
  same(c.second, b.value, key);
  const errors = ['se128', 'se256', 'se512'].map(k => Math.hypot(f[k], b[k]));
  same(c.independent_se256, errors[1], key);
  console.log(key.padEnd(12), ...errors.map(se => (c.diff / se).toFixed(3)));
}
assert.equal(overlap, 12);
for (const k of ['first', 'second', 'diff', 'independent_se256']) {
  same(contrast.get('g4')[k], 12 * contrast.get('D')[k], k);
}
