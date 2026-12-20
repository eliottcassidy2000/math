# Mass fibers are large, but the CRT score orders their sparse suffixes

The recent [two-read recovery from mass and R](https://github.com/eliottcassidy2000/abstract-structures/blob/e4a5efaa143e221a9d66406e3c155bffb74c99ab/abstract-concepts/gilbreath-crt-two-reads-decode-spaced-tail.md) keeps a second observable. There is an exact reason not to drop it: every sufficiently small positive mass has **uncountably many distinct genuine prime-bank tails**, even at cube-scale separation. On the other hand, with a common CRT prefix, the **mass and raw signed score** already distinguish every one of these tails. At fixed mass the ordering is lexicographic in descending reciprocal weights, with no greediness or optimality assumed for the two compared tails.

The weights are x=1/(p-27) for distinct ordinary primes. Fix C=8192 and allow x_(i+1)≤C x_i^(4/3). All statements here use small weights at the explicit cube-regime scale from the [finite roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md). No claim is made that all such tails are allowable optimizing continuations.

## 1. A binary tree of genuine tails at every small total

For any remaining mass u>0 sufficiently small, the [two-prime cube input](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md) gives two distinct shifted reciprocal weights a,b strictly below u with deficits at most 32 u^(4/3). This follows for both weights by using the second prime in the source's two-interval bound: the shifted denominators exceed 1/u by at most 12(1/u+27)^(2/3). Both are ≥u/2. Choose either, subtract it, and repeat at the new positive remainder. Remainders at least halve, so every infinite path has total exactly the original m. Also every next weight is smaller than 32 u^(4/3) ≤ 32·2^(4/3) a^(4/3) < C a^(4/3); no prime can repeat. Two paths that first diverge select different largest remaining weights, so the resulting decreasing sequences differ. Conversely the map from infinite binary choices into tails with the ℓ¹ metric is continuous, because a common prefix leaves at most a geometrically small shared remainder. These are genuine prime **marks**, not prescribed consecutive primes.

## 2. One raw score breaks every same-mass tie at a common prefix

Write G=−1+4P1−4P2+P4. Suppose two distinct sparse tails share one fixed prefix, have the same mass m, and total mass including the prefix lies in the usual crossover range [log 2,log 3]. All individual weights are ≤1/64. Append any common initial tail marks to the prefix, and denote the common remaining mass by m again. Let a>b be the first differing weights. Assume m is so small that
```
2C m^(1/3) ≤ 1/4,        72·2^(7/3)C^(10/3) m^(1/9) < 9/128.
```
These are satisfied in particular for m≤2/Q with the roster's astronomical Q, and remain true after consuming common marks. Then the bank starting with a strictly wins.

For a fixed head weight z, lump all other weights, of mass r=m−z, into one slot. If U,V,W are the current prefix coefficients, the lumped score is U−Vm+W z(m−z). The [pair-transfer inequality](https://github.com/eliottcassidy2000/math/blob/a7e7ab69eca879f3b3b80274ceaacd4630c8a0d6/research/gilbreath-crt-asymptotic-forced-prime-recursion.md) gives W<−1/8 in this range. Each tail has r≤2C z^(4/3)≤m/4, so z≥3m/4. The derivative of the lumped score across this range is W(m−2z)≥m/16. Distinct shifted even denominators imply a−b≥2ab≥9m²/8. Thus the two lumped scores differ by at least 9m³/128 in favor of a.

Lumping the rear can overestimate the exact score but cannot underestimate it: at fixed total the single remainder slot majorizes the rear profile, and the pair-transfer inequality extends by finite approximation to summable tails. The error in absolute value is at most 36 e2(rear) by the quadratic product bound applied in the three channels. If y is the next weight, then e2(rear)≤r(r−y), and r−y≤2C y^(4/3)≤2C r^(4/3) by separation. Hence the loss from the lumped score is at most
```
72 C r^(7/3) ≤ 72·2^(7/3) C^(10/3) m^(28/9).
```
Only the high lumped score needs to be debited because the low lumped score is already an upper bound. Since 28/9>3, the specified smallness condition makes the comparison strict. The argument includes a finite last mark by taking absent later weights to be zero.

Thus all sparse completions at the same mass and same named prefix are strictly score-ordered by the first differing mark. In particular, there cannot be two different zero-score completions at that mass for a shared prefix, **even without the greedy theorem**. This does not order two unrelated prefixes through Q: their coefficients U,V,W can differ, and that is exactly where roster ties remain open. The uncountable fixed-mass family in part 1 imposes no score equation, so it is not a family of tied optimizers.
