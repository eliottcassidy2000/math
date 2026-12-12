"use strict";
// node 04-computation/verify_ninth_power_ladder_minimum_20261212.js
const last = 32, split = 13, base = 2 ** 39, half = base / 2;
const pow = Array.from({ length: last + 2 }, (_, i) => Number(BigInt(i) ** 9n));
const pre = [];
for (let i = 0, z = 0; i <= last; i++) pre.push(z += pow[i]);
if (!Number.isSafeInteger(pre[last]) || pre[split] >= half ||
    !Number.isSafeInteger(256 * base)) throw Error("unsafe key arithmetic");

const table = new Float64Array(3 ** split);
let cursor = 0;
function build(j, s, p, m) {
  if (!j) { table[cursor++] = (16 * p + m) * base + half + s; return; }
  build(j - 1, s, p, m);
  build(j - 1, s + pow[j], p + 1, m);
  build(j - 1, s - pow[j], p, m + 1);
}
build(split, 0, 0, 0);
table.sort();
function has(k) {
  let lo = 0, hi = table.length;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (table[mid] < k) lo = mid + 1;
    else hi = mid;
  }
  return table[lo] === k;
}
function possible(j, p, m, s) {
  return p >= 0 && m >= 0 && p + m <= j &&
    s <= pre[j] - pre[j - p] && s >= -(pre[j] - pre[j - m]);
}
const all = [], census = [];
for (let M = 19; M <= last; M++) {
  // Modulo 19, each nonmultiple contributes +1 or -1 and the
  // signed sum must vanish as an integer: it has absolute value <=17.
  // This forces the unique available multiple of 19 to occur.
  const signs = [];
  let queried = 0, hits = 0;
  function low(j, required, p, m, chosen) {
    if (!j) {
      if (required || p || m) return;
      const v = [...chosen, ...signs];
      const a = v.filter(x => x > 0).sort((x, y) => x - y);
      const b = v.filter(x => x < 0).map(x => -x).sort((x, y) => x - y);
      const sum = a.reduce((s, x) => s + BigInt(x) ** 9n, 0n);
      if (sum !== b.reduce((s, x) => s + BigInt(x) ** 9n, 0n))
        throw Error("false arithmetic match");
      all.push({ M, a, b, sum: sum.toString() });
      hits++;
      return;
    }
    if (!possible(j, p, m, required)) return;
    low(j - 1, required, p, m, chosen);
    chosen.push(j);
    low(j - 1, required - pow[j], p - 1, m, chosen);
    chosen.pop();
    chosen.push(-j);
    low(j - 1, required + pow[j], p, m - 1, chosen);
    chosen.pop();
  }
  function high(j, s, p, m) {
    if (!possible(j, p, m, -s)) return;
    if (j === split) {
      if (Math.abs(s) >= half) return;
      queried++;
      if (has((16 * p + m) * base + half - s)) low(split, -s, p, m, []);
      return;
    }
    if (j !== 19 && j !== M) high(j - 1, s, p, m);
    signs.push(j);
    high(j - 1, s + pow[j], p - 1, m);
    signs.pop();
    signs.push(-j);
    high(j - 1, s - pow[j], p, m - 1);
    signs.pop();
  }
  high(M, 0, 9, 8);
  census.push([M, queried, hits]);
}
if (all.length !== 1 || all[0].M !== 32 || all[0].sum !== "35825434728084" ||
    BigInt(pow[33]) <= BigInt(all[0].sum)) throw Error("unexpected census");
console.log(JSON.stringify({ census, all, nextPower: pow[33] }, null, 2));
