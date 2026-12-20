# Two extra greedy slots give a finite dominance-or-crossing test

Consider the length-23 **fixed-carrier CRT crossover**, not consecutive-prime attainment. Use the [finite optimizer roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md), with [Gauss's linear entrance window](https://github.com/eliottcassidy2000/math/blob/0ba46905132bb2c8639b6d8bfc86c09e2d5dbd09/research/gauss-gilbreath-crt-roster-linear-entrance-window.md) or [Shannon's narrower window](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md). Use only valid branches containing the mandatory common prefix and satisfying the cube entrance hypotheses.

**Result.** For two distinct branches, read through the longer entrance prefix and then two more greedy slots, comparing at equal ranks. Orient the pair so that X has the larger first differing weight. If its cumulative weight is never smaller through the read, then X's exact total is strictly larger. In particular, any exact tie requires an observable reversal in the cumulative weights within this finite window. A reversal alone does not certify either equality or an inequality between totals.

## A rational comparison before the uniform cutoff

For descending weights write G(x)=−1+4∏(1−x_i)−4∏(1−2x_i)+∏(1−4x_i). If two full profiles have equal total and one majorizes the other, [the pair-transfer argument](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) applies on total mass [log 2,log 3] with each slot at most 1/64. Its coefficient on the two-slot product is at most −1/8: the normalized bound there is at most −89/675 and the omitted positive multiplier 4A_1 exceeds one since A_1≥3^(−64/63)>1/4. Thus G(x)−Σx_i²/16 is Schur-convex, by the same equalizing transfers.

Suppose all prefix sums of X through rank n dominate those of Y. Let δ>0 be the weight difference at the first differing coordinate, and let t_X,t_Y be the exact rational caps at rank n. Assume t_X<x_n and t_Y<y_n, and that the cube-regime error estimate already applies. The test is

    64000 t_X^(7/3) < δ²/16.

This is an entirely rational comparison after cubing both positive sides. Then the exact total L_X exceeds L_Y.

To prove it, suppose L_X≤L_Y. Keep Y's first n weights and reduce only its tail to obtain total L_X, possible since S_Y(n)≤S_X(n)≤L_X. Its score is at least zero: varying tail weights below the mandatory common prefix has slope −V with V>0.39 by the [compactified score derivative bound](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md) (the perturbation is at most 36 times the tiny unfixed mass). This also holds in the limit for an infinite tail.

Lump the tail of each profile into one slot, obtaining sorted finite profiles x*, y* of common mass L_X. Sortedness follows from t_X<x_n and t_Y<y_n. Lumping only improves Y's score, by pair transfers and convergence of the products, so G(y*)≥0. The prefix inequalities now give x* majorizing y*. The gap of their squared sums is at least δ². Indeed for every threshold between the first differing entries, the difference of the sums of positive parts is at least x_j minus the threshold, because entries before j agree and later y entries cannot contribute. Elsewhere the difference is nonnegative by majorization. Integrating and doubling gives the claim. Therefore G(x*)≥δ²/16.

But G(x*)=V_X(S_X(n)+t_X−L_X) since its final slot is exactly the true remaining mass. The [certified cube-regime debit](https://github.com/eliottcassidy2000/abstract-structures/blob/7181167fdc021058a04d8da337adfca119731322/abstract-concepts/gilbreath-greedy-crt-certified-cap-tail-rate.md) gives S_X(n)+t_X−L_X≤4000 t_X^(7/3), and V_X≤16. This contradicts the rational test.

## Why two additional reads suffice

In the linear roster each entrance cap is at most 1/Q, each stored shifted prime coordinate is at most M=4Q/3+60<2Q−2, and the cube estimate is t_next≤32 t^(4/3). Two distinct branches must first differ at some rank with at least one shifted prime coordinate ≤M; otherwise both prefixes agree through both entrances and their deterministic continuations agree. Distinct shifted primes have spacing at least two. Hence δ≥2/[M(M+2)]>1/(2Q²), even if the smaller-weight branch's first differing coordinate lies beyond M.

Set n to two beyond the larger entrance rank. Both branches have taken at least two strict greedy steps, the caps are smaller than the last weights, and

    t_X≤32^(7/3) Q^(−16/9),
    64000 t_X^(7/3) < 2^44 Q^(−112/27) < 1/(64Q⁴) < δ²/16.

For the middle comparison Q≥2^400 is more than enough, since 400·(4/27)>50. This gives the claimed finite rank budget without a numerical evaluation of either infinite sum.

The archival mechanisms have different jobs: the [Ferrers prefix envelope](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) orders sorted horizontal slices; [marked-state compactification](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md) preserves the otherwise lost tail mass when making the comparison at a common budget; [cap telescoping](https://github.com/eliottcassidy2000/abstract-structures/blob/7181167fdc021058a04d8da337adfca119731322/abstract-concepts/gilbreath-greedy-crt-certified-cap-tail-rate.md) quantifies the error of replacing the marked tail by one fractional slot. The test certifies ranking only for pairs without a sufficiently early crossing, not uniqueness of the maximizing roster branch or a prime-gap theorem.
