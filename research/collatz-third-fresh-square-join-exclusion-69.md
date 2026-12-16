# The third fixed-pair Collatz square join is excluded through 69 inverses

For the fixed (32,32) winning pair and every rung k≥7, there is no third fresh raw-square join from a smaller positive source on the initial repeated 110 ascent through reverse length 69. The original pair is genuine. The exclusion does not cover other pairs, later landings, or general Collatz.

In the [68-layer replay](https://github.com/eliottcassidy2000/math/blob/822dfe1d58aca4c7c28b188d45901cc3e293e726/research/collatz-third-fresh-square-join-exclusion-68.md), use `enumerate(69)` and replace its count and ledger assertions by:
```js
assert(result.counts.join()==="52751070,2772580");
assert(JSON.stringify(ledger)===JSON.stringify({
  1459:49,3457:8,3467:1,3583:17,3701:1,3889:20,4801:2,
  4831:1,4999:1,5119:3,6803:6,7883:6,9137:1
}));
```
The stated ledger has 116 members. No new prime is needed, and the last veto is 9,137. The run precomputed slope comparisons and ternary residues per (landing, inverse length, number of odd inverses), and streamed each survivor into the same checks. In more detail: for the state a,D, c and remaining length n, its smallest possible continuation compares slope a·2^n against D·3^n. When slopes tie, prune when 2^j c·2^n ≥ −4D·3^n−D·2^n, which is the original affine comparison after clearing denominators. At a given (landing, length, odd count), use the precomputed target −a B₀·2^(−j) modulo 3^min(h,g+22), with B₀ the pinned residue modulo 3^22. The extra digit for the multiple-of-three test must be retained only when h<g+22. The archived height bound justifies the slope-first rule. Checking landing blocks q=1 through 5 produced all the listed passes; the rest of the full allowed landing range gave zero. This was independently cross-matched at layer 68 against the unstreamed version before running layer 69.
