# Exact exponential crowding charge for Collatz exit phases

This refines [Hardy's exact-period phase grid](https://github.com/eliottcassidy2000/math/blob/320f39bc54302b92f0d5f895b1596a62a0d16398/research/hardy-collatz-exact-period-phase-grid-exit-rearrangement.md) by retaining the exponential instead of only a conservative tangent. On the same 447 [Banthia period inputs](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv), it gives **122,394,257,633,347** odd sites at or above twice the minimum. The unlisted tail still follows from Hardy's >139 trillion bound. This rules out shapes, not periods.

Put λ=ln 2, a=log2(3/2), and z=a−t for an exit image of phase t. Its loss from the ideal phase weight is at least exp(λz)/3. Let there be e such images and let B be the discrepancy allowance for a phase interval in a cycle of length k. As in the phase grid proof, at most ku+B of the images have 0<=z<=u. Put η=(e−B)_+/k; then η<=a. The layer-cake formula gives the following *exact envelope from this arc-count information*:

    total exit loss >= e/3 + (k/3) [(exp(λη)-1)/λ − η].

Indeed integrate (λ/3)exp(λu)·k(η−u) for 0<=u<=η. The corresponding relaxed measure attains this: place min(B,e) at z=0 and the remainder with density k on [0,η]. For 0<=B<=k it can be part of a full-circle measure with the same arc allowance by putting the remaining uniform mass outside this segment and deleting a total length B/k from the rest of the circle (if e<B, use B at the endpoint in the full measure, with only e marked). Thus improving past the exponential version in the continuous relaxation needs more than a uniform cap on arc populations. Positive distinct Collatz sites do not realize that relaxed measure exactly.

For rational replay use c=693/1000<λ, x=(e−B)_+, and debit c x²/(6k)+c² x³/(18k²) beyond e/3. The discarded terms are positive. For unmarked high sites keep the loss 1/4. The extra e-dependent loss above s/4 has derivative at most 1/12+c/3+c²/6<2/5, so the same e=s elimination is valid when r·3^(r+2)D/S>=2/5 using the lower log endpoint D/S. In every row the test at s=k passes because its population surplus is negative and the rational cap is positive (C−1/3−c/6−c²/18>0). The relaxed inequality at e=s is a convex polynomial test in s, hence its accepted integers form an interval ending at k. The exact integer cutoff from Hardy's program requires changing just these lines:

```js
  if(5n*r*E<2n*S)continue;
   const U=18000000n*k*k;
   const loss=2079000n*k*x*x+480249n*x*x*x;
   return H*U*E*(3n*k-3n*(r+1n)*s-4n*(r+1n)) < S*(U*(3n*C*k-H*s)-3n*H*loss)
```

The replay returns 447 rows, B<=808, and minimum at the first row with r=33. The first four quotas are 122394257633347, 134710074883351, 147219442761376, 157372694390746.

The overlap count is a shared-witness constraint, not a second copy of an exit. It uses the [height envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md) for reciprocal cost, the [common packet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) for an agreed exit set, and the [CRT column distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) for the independent mod-3 filter on actual terminal images. The analogy with the prime first-hit problem is exact only at the level of a necessary read: a marginal arc or residue census cannot certify that a specified lattice site is occupied.
