// Exact finite replay for the four-read CRT bank. Run with node.
import assert from "node:assert/strict";
const words = [[0,0,0], [0,1,1], [1,0,1], [1,1,0]];
const primes = [2,3,5];
const cases = [
  [[0,1], [6,9]], [[0,2], [5,10]], [[1,2], [3,12]],
  [[0,1,2], [7,11,13,14]]
];
const cardinality = mask => mask.toString(2).replace(/0/g, "").length;
for (const [slots, expected] of cases) {
  const M = slots.reduce((n,i) => n * primes[i], 1);
  let best = 5, optimal = [];
  for (let mask = 0; mask < 16; mask++) {
    let survivors = 0;
    for (let x = 0; x < M; x++) for (let y = 0; y < M; y++) {
      const mark = [x,y];
      if (words.every((w,e) => !(mask & 1 << e) ||
          slots.every(i => mark[w[i]] % primes[i] === 0))) survivors++;
    }
    // The complete bank's kernel on (Z/M)^2 consists only of (0,0).
    if (mask === 15) assert.equal(survivors, 1);
    if (survivors !== 1) continue;
    const size = cardinality(mask);
    if (size < best) { best = size; optimal = []; }
    if (size === best) optimal.push(mask);
  }
  assert.deepEqual(optimal, expected);
  console.log(slots.map(i => primes[i]).join(","), best, optimal.join(","));
}
