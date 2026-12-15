# Edge-eight binary spike: exact debt profile through depth 128

The [all-depth seven-edge certificate](https://github.com/eliottcassidy2000/math/blob/71ce3efb592928001bb9f5b11ce7058f73e9659a/research/gilbreath-single-spike-seven-edge-binary-certificate.md) gives depth plus one. The [first edge-eight break](https://github.com/eliottcassidy2000/math/blob/0551d03da20bc54fc1a2e905253859166b26821d/research/gilbreath-single-spike-edge-eight-first-break-exact-depth.md) is at depth 24, with exact threshold 29. That +5 does not persist as a uniform budget: **the exact depth-44 threshold is 51**, and **d+7 suffices for every d through 128**, with equality at depths 44 through 47, 76 through 79, and 108 through 111. No all-depth claim is made.

## Exact per-row profile and replay

Normalize binary range to 1 and put the spike eight sites from the right edge. Number the affected stripe columns by q=0,...,8 from the moving left live boundary. At time t the live slope is `[q & t = q]` by Pascal parity. The boundary intercept is the initial spike-site background minus H-independent cumulative quiet input `sum h_j`; relative to this common live intercept, write the entire strip as v[0],...,v[8], with v[0]=0. Each h is a binary quiet boundary cell. At equal slopes take the absolute difference of relative intercepts; at different slopes take the live side minus the flat side and add h. Write D=t−sum h_j, the accumulated number of zero bits in the input.

When the initial spike-site background is zero, the largest required amplitude in row t is t+max(-D-v[q]) over all realizable live positions. When the initial spike-site background is one, the same set of initial relative states is possible and there is an extra 1 in every live intercept, so it cannot increase the threshold. Any input h word is realizable with any fixed right strip: the quiet cell immediately left of the moving boundary at time t is the XOR of a left interval of length t+1, and the fresh leftmost bit has coefficient one. Thus it may be solved recursively. This is a surjective triangular map, not an assumption of statistical independence.

Keep the least D for each vector, at its time phase. The next vector depends on v and h but not D, and replacing D by a smaller value can only worsen the bound for all future continuations. Flat cells are nonnegative by construction. The full-cone threshold through depth d is the prefix maximum of row thresholds t+E(t): if all live affine values are nonnegative, the actual absolute differences follow the designated branches by induction, including at ties; a negative prediction certifies failure.

```js
let tab = new Map(), profile = [], largest = 0;
for (let b = 0; b < 256; b++) {
  const v = [0, ...Array.from({length: 8}, (_, i) => (b >> i) & 1)];
  tab.set(v.join(","), [v, 0]);
}
const live = (q, t) => (q & t) === q;
for (let t = 0; t < 128; t++) {
  const next = new Map(); let E = 0;
  for (const [v, D] of tab.values()) for (let h = 0; h < 2; h++) {
    const w = [0], d = D + 1 - h;
    for (let q = 1; q <= 8; q++) {
      const a = live(q,t), b = live(q-1,t), x = v[q]-v[q-1];
      w[q] = a === b ? Math.abs(x) : (a ? x : -x)+h;
      if (live(q,t+1)) E = Math.max(E,-d-w[q]);
    }
    const k = w.join(","), old = next.get(k);
    if (!old || d < old[1]) next.set(k,[w,d]);
  }
  tab = next; profile.push(E); largest = Math.max(largest,tab.size);
}
const Z = (n) => Array(n).fill(0), R = (n,x) => Array(n).fill(x);
const A = [...Z(7),...R(4,4),...R(4,7),0], B = [...Z(7),...R(4,5),...R(4,6),0];
const expected = [...Z(11),...R(4,1),0,...Z(7),...R(8,5),0,
                  ...A,...B,...A,...B,...A,...B];
if (String(profile)!==String(expected) || largest!==445174 || tab.size!==107110)
  throw Error("unexpected exact profile");
```

A literal first mismatch at depth 44 uses the binary board
```
01000101010001001100010000001100000000000001000000000
```
Add 50 at index 44 (zero-based). The first 43 rows agree, but row 44, index 8, has actual value 1 instead of the affine −1. The checked row envelope alternates between the A and B blocks from depth 33 onward in this range; exact values at finite depths do not prove eventual periodicity or an all-depth +7 budget. A proof of either would need a bound or affine stratification of the unbounded return states, not just a repetition in projected output.

**Infinite lower bounds in four phases.** The [zero-deficit reset](https://github.com/eliottcassidy2000/math/commit/2f594e3f7a64d1ff1ca92d01e03a759fadbd2dd6) of 32 ones brings the all-zero relative vector back to itself. Its recurrence can be checked by applying the loop's 32 one-steps to v=0. The literal board above starts from relative vector zero and has quiet trace `11111111111111011111110011011111110000001111`. That trace gives E=7 at depth 44; appending `00` gives E=7 at depth 46, by the same recurrence. Prefixing any number of resets lifts both witnesses, so +7 is necessary at d=44+32k and d=46+32k for every k>=0. This is a lower bound only.
