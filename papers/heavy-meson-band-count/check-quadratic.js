// Check the local coefficient (17) on the full fermion Fock space, without
// a pair-space ansatz for the electric term. Sites start at 1. No fitting.
'use strict';
const assert = require('node:assert/strict');

function add(w, state, a) {
  const b = (w.get(state) || 0) + a;
  assert.ok(Number.isSafeInteger(b));
  if (b) w.set(state, b);
  else w.delete(state);
}
function combine(w, v, k) {
  for (const [state, a] of v) add(w, state, k * a);
}
function dot(v, w) {
  let total = 0;
  for (const [state, a] of v) {
    total += a * (w.get(state) || 0);
    assert.ok(Number.isSafeInteger(total));
  }
  return total;
}
function parity(n) {
  let sign = 1;
  for (; n; n &= n - 1) sign = -sign;
  return sign;
}
// The matrix unit creates at (i,a) after annihilating at (j,b).
function unit(w, v, i, a, j, b, weight) {
  const x = 1 << (3 * (i - 1) + a);
  const y = 1 << (3 * (j - 1) + b);
  for (const [state, amp] of v) {
    if (!(state & y)) continue;
    const rest = state ^ y;
    if (rest & x) continue;
    add(w, rest | x, weight * amp * parity(state & (y - 1)) * parity(rest & (x - 1)));
  }
}
function hop(v, i, j) {
  const w = new Map();
  for (let a = 0; a < 3; ++a) unit(w, v, i, a, j, a, 1);
  return w;
}
for (const N of [2, 4, 6, 8]) {
  const pairs = [];
  let sea = 0;
  for (let e = 2; e <= N; e += 2) {
    sea |= 7 << (3 * (e - 1));
    for (let o = 1; o < N; o += 2) pairs.push([o, e]);
  }
  const vacuum = new Map([[sea, 1]]);
  // X is twice the skew rotation generator.
  function X(v) {
    const w = new Map();
    for (const [o, e] of pairs) if (Math.abs(o - e) === 1) {
      combine(w, hop(v, e, o), 1);
      combine(w, hop(v, o, e), -1);
    }
    return w;
  }
  // 6 times the left colour Casimir summed over cuts, by the SU(3) Fierz identity.
  function K(v) {
    const w = new Map();
    for (let l = 1; l < N; ++l) {
      function charge(u, a, b) {
        const out = new Map();
        for (let i = 1; i <= l; ++i) unit(out, u, i, a, i, b, 1);
        return out;
      }
      for (let a = 0; a < 3; ++a) for (let b = 0; b < 3; ++b) {
        combine(w, charge(charge(v, b, a), a, b), 3);
        combine(w, charge(charge(v, b, b), a, a), -1);
      }
    }
    return w;
  }
  const basis = pairs.map(([o, e]) => hop(vacuum, o, e));
  const once = basis.map(X), electric = once.map(K);
  const xv = X(vacuum), xxv = X(xv);
  assert.equal(K(vacuum).size, 0);
  assert.equal(dot(xv, K(xv)), 24 * (N - 1));
  function A2(i, j) {
    let count = 0;
    for (let l = 1; l <= N; ++l) {
      if (Math.abs(i - l) === 1 && Math.abs(j - l) === 1) count++;
    }
    return count;
  }
  for (const [i, [o, e]] of pairs.entries()) {
    const di = Math.abs(o - e);
    const residual = K(basis[i]);
    combine(residual, basis[i], -8 * di);
    assert.equal(residual.size, 0);
    const first = hop(xv, o, e);
    combine(first, once[i], -1);
    first.delete(sea);
    assert.equal(first.size, 0); // centering removes the linear change
    const second = hop(xxv, o, e);
    combine(second, X(hop(xv, o, e)), -2);
    combine(second, X(once[i]), 1);
    for (const [j, [p, f]] of pairs.entries()) {
      const dj = Math.abs(p - f);
      assert.equal(dot(basis[i], basis[j]), i === j ? 3 : 0);
      // Multiply (20) by 3 (source norms) times 2*2^2*6 = 144.
      const curvature = 2 * dot(once[i], electric[j]) -
          8 * (di + dj) * dot(once[i], once[j]) - (i === j ? 144 * (N - 1) : 0);
      const walls = Number(o === 1) + Number(e === N);
      const adjacent = di === 1 && dj === 1 && Math.abs(o + e - p - f) === 2;
      const expected = (i === j ? 48 * (-8 + walls) : 0) - 48 * Number(adjacent);
      assert.equal(curvature, expected);
      assert.equal(dot(basis[j], second), 0 - 3 * ((f === e ? A2(p, o) : 0) + (p === o ? A2(f, e) : 0)));
    }
  }
  console.log('N =', N, 'checked', pairs.length ** 2, 'electric and source matrix elements');
}
