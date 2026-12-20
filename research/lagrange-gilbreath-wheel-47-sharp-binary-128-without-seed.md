# The 47-wheel already gives the common binary row 128

The exact row-110 certificate and a late common binary row have different costs. On the 262,144-gap fixture beginning at 3, give **only** the standard four-wide bands split by parity and tests at the odd primes through **47**. Do not give any exact gap magnitudes, seed parity, internal prime positions or the right endpoint. Every compatible tape has a safe normalized leading wall through row 128, and **the entire row 128 is common and binary**. This deadline is sharp: [the 1,021-wheel witness](https://github.com/eliottcassidy2000/math/blob/71a7b7e96717c9a9ac3df8f9fc190bf5e5fe99c9/research/lagrange-gilbreath-wheel-1021-binary-128-no-queries.md) also passes the weaker 47-wheel, remains nonbinary through row 127 and catches up at 128.

## What changes in the certificate

Use the linked-position, primitive-excursion, one-sided live-frontier decomposition in [Erdős's fixed 18-prime exact-row replay](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md), but continue the integer replay to 128 and drop the requirement to identify row 110. Omit the four extra moduli 67, 71, 761, 1223. There are no open displacement paths. Within each interacting group check each compatible nonempty excursion selection, and retain the maximum live frontier over the whole group. The frontier prevents interaction with all later groups, so checking each group is sufficient even though the number of globally compatible tapes is much larger. Each replay agrees with the reference by row 128 and preserves the earlier wall. The canonical reference itself is binary at 128. The run checks **110,284** nonempty group selections.

To replay, take the single JavaScript block from the linked Erdős note and keep the fixture, `wheelPath`, and `certify` definitions. In `certify` only, make these replacements:

```js
// Set the comparison deadline to 128.
const N=low.length,D=128,nom=wheelPath(low,Q),p=nom.r;
// In the final wall/seed assertion replace the lane predicate by:
R[D].some(v=>v>1)
// Replace the example call and its assertions after the definitions by:
const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], v=certify(low,Q);
if(v.total!==110284)throw Error("replay");
```

The optional two further rows computed by the source remain binary and need not be used. This certifies the finite wall and stable tail, not the requested *exact* earlier seed at 110 (which the stronger panel verifies) and not renewal for arbitrary prime prefixes.
