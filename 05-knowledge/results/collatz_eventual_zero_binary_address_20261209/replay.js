"use strict";
const assert = (ok, msg) => { if (!ok) throw Error(msg); };
const cap = 8;
const witnessBits = [[], [0], [0,1], [0,1,2], [0,1,3,4],
  [0,1,3,4,39], [0,1,3,4,45,49], [0,1,2,6,39,47,98],
  [0,1,2,6,39,47,98,339]];
const expected = [1,2,4,7,59,137,214,365,552];
const value = bits => bits.reduce((a, b) => a + (1n << BigInt(b)), 0n);
let level = [[0n, 0n, 1n, 0]], j = 0, leaves = 0, peak = 0;
const best = Array(cap+1).fill(0), smallest = Array(cap+1).fill(null);
while (level.length && j < 552) {
  const next = [], bit = 1n << BigInt(j), denominator = bit << 1n;
  for (const [rep, image, pow3, weight] of level) {
    for (let b = 0; b <= 1 && weight + b <= cap; b++) {
      const n = b ? rep + bit : rep;
      const y = b ? image + pow3 : image;
      const odd = y & 1n;
      const newPow = odd ? 3n * pow3 : pow3;
      const z = odd ? (3n * y + 1n) >> 1n : y >> 1n;
      const w = weight + b;
      if (newPow > denominator) {
        next.push([n, z, newPow, w]);
      } else {
        leaves++;
        if (n > 1n) assert(z < n, "coefficient cut without real descent");
        else if (n === 1n) assert(j + 1 === 2 && z === 1n && newPow === 3n, "seed 1");
        else assert(j === 0 && z === 0n && newPow === 1n, "seed 0");
        if (j + 1 > best[w] || (j + 1 === best[w] && n < smallest[w])) {
          best[w] = j + 1;
          smallest[w] = n;
        }
      }
    }
  }
  level = next;
  j++;
  peak = Math.max(peak, level.length);
}
assert(!level.length && j === 552 && leaves === 618417 && peak === 117311, "tree totals");
for (let w = 0; w <= cap; w++) {
  assert(best[w] === expected[w] && smallest[w] === value(witnessBits[w]), "record");
}
console.log(JSON.stringify({maxima:best, witnessBits, leaves, peak}));
