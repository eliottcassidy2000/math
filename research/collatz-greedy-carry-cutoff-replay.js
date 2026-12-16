// Node.js, no dependencies. Every arithmetic decision is exact.
'use strict';
const assert = require('node:assert/strict');
const N = Number(process.argv[2] || 32768);
assert(Number.isSafeInteger(N) && N >= 1);
const need = new Uint32Array(N + 1);
let p = 1n, d = 1n, carry = 0n, k = 0, cap = 0n, peak = 0;
for (let j = 1; j <= N; ++j) {
  d *= 2n;
  if (p < d) {
    const h = carry / (d - p);
    if (h > cap) { cap = h; peak = j; }
    carry = 3n * carry + d / 2n;
    p *= 3n; ++k;
  }
  need[j] = k;
}
const M = Number(cap);
assert(Number.isSafeInteger(M));
let nodes = 0, shortLeaves = 0, maxTime = 0, arg = 0;
function check(x, j) { if (j > maxTime) { maxTime = j; arg = x; } }
function singleton(x, u, j, k) {
  while (j < N && u < 2**50) {
    const e = u % 2;
    k += e; ++j; u = e ? (3*u+1)/2 : u/2;
    if (k < need[j]) { assert(u < x, [x,j,u].join(',')); check(x,j); return; }
  }
  if (j === N) return;
  let z = BigInt(u);
  while (j < N) {
    const e = z & 1n; k += Number(e); ++j;
    z = e ? (3n*z+1n)/2n : z/2n;
    if (k < need[j]) { assert(z < BigInt(x), [x,j,z].join(',')); check(x,j); return; }
  }
}
function visit(x, u, j, k, two, three) {
  ++nodes;
  if (j && k < need[j]) {
    ++shortLeaves;
    assert(u < x, [x,j,u].join(','));
    check(x,j);
    return; // negative slope minus identity: all larger lifts also drop here
  }
  if (j === N) return;
  if (x + two > M) { singleton(x,u,j,k); return; }
  const e = u % 2, v = u + three;
  assert(v < 2**50); // even 3v+1 is still exactly representable
  visit(x, e ? (3*u+1)/2 : u/2, j+1, k+e, 2*two, e ? 3*three : three);
  visit(x+two, e ? v/2 : (3*v+1)/2, j+1, k+1-e, 2*two, e ? three : 3*three);
}
if (M >= 2) visit(2,2,0,0,1,1);
if (N === 32768) {
  assert.equal(cap, 206178386n);
  assert.equal(peak, 24727);
  assert.equal(nodes, 6419061);
  assert.equal(shortLeaves, 502524);
  assert.equal(maxTime, 376);
  assert.equal(arg, 63728127);
}
console.log({N, cap:String(cap), peak, nodes, shortLeaves, maxTime, arg});
