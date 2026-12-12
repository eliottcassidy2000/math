# Tolerant divisor coverage up to square-root-minus flip radii

2026-12-12. Refines [the arbitrary-length gcd split](https://github.com/eliottcassidy2000/math/commit/bde391ee38b2aba10cd89540b2b35cde133fa5f5) and [Euler's polynomial-radius improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1797057893998339). The full divisor law and the primorial Dickman crossover hold uniformly whenever

    1≤r,     r²(τ(m)+log m)=o(m).

In particular **r≤m^(1/2−ε)** is allowed for every fixed ε>0. Here τ(m) is the ordinary number of divisors. With V_r the length-m Hamming ball size, the bank time is still divided by V_r and the divisor correction is unchanged, in either the Poisson or fixed-size bank. This does not assert the formula at the square-root boundary itself.

The proof retains the short/good/full partition of the earlier theorem, but uses different gcd cutoffs for proper and full periods.

## 1. Ball overlaps and short orbits

For any distinct centers the intersection fraction is O(r/m), by Euler's outer-sphere first-moment argument. For distance j≥3 it is O((r/m)²): two shells below the boundary have this mass; on the penultimate shell at least (j−1)/2 disagreement coordinates must flip, so multiply its O(r/m) mass by another O(r/m) from Markov; on the outer sphere at least j/2≥2 must flip, so the second factorial moment gives the same order. These estimates are uniform for r=o(m).

All distinct lifts of one proper period d have physical distance at least m/d≥3. For different periods d,e, remove a common dyadic twist (multiply pointwise by any antiperiodic word of half-period equal to the common dyadic core). Both resulting words become ordinarily periodic. Inside each residue modulo gcd(d,e) the comparison is a rectangular grid of row bits against column bits; any mismatching grid has at least its smaller side in mismatches. Repeating the grid gives distance at least min(m/d,m/e). Thus with the earlier cutoff R=m^(5/12), every pair of distinct short words is farther than 2r and their balls are exactly disjoint.

## 2. Proper-period intermediate bank: a fixed gcd cutoff

For an orbit of size 2d, d<m, the quadratic overlap bound gives by Cauchy–Schwarz a union volume at least

    2d V_r / (1+O(d r²/m²)) = 2d V_r(1−o(1)).

This permits a fixed small cutoff δ, for example 1/8, for the ratio gcd(d,s)/d of any shift s at distance ≤4r. An orbit admitting a shift below that cutoff has at most m^O(r) 2^(δd) possible seed words as in the earlier gcd proof. It must have d≥m/(4r), and its miss exponent is (log 2−o(1))d by the new volume bound. The factor m^O(r) is negligible compared with exp(Ω(d)) since r² log m=o(m). In fact this entire exceptional contribution is exponentially small in m/r.

Every other proper orbit has only O(1) near-shifts, since the reduced denominators are bounded by 1/δ. Its volume is 2d V_r(1−O(r²/m²)), giving a miss exponent error O(r²/m)=o(1). Thus intermediate periods d>R still contribute only m^(−1/12+o(1)) total misses at the top coupon center, exactly the reciprocal divisor estimate from the fixed-radius proof.

## 3. Full-period bank: count high-gcd shifts by divisors, not all denominators

For d=m keep the cutoff δ=c/r, with c sufficiently small. The linear ball-overlap bound gives a universal neighborhood lower fraction Ω(1/r), as before. Low-gcd near-shifts count at most m^O(r)2^(c m/r) words, which are negligible against their miss cost exp(−Ω(m/r)) by r² log m=o(m).

For the remaining full orbits, the number of near-shifts is not merely O(r²). Every denominator m/g divides m, and each denominator ≤r/c supplies at most 2φ(m/g) twisted shifts. Hence their number is **O(r τ(m))**. The total relative volume loss from those shifts is O(r² τ(m)/m)=o(1). Full orbits with any near-shift still have at most m^O(r)2^(m/3) possible words by the signed-cycle monodromy argument. All of these exceptional full targets are therefore covered with probability 1−exp(−Ω(m)) after the low-gcd exceptions are separately removed.

Good full orbits retain disjoint balls internally. Distinct good full orbits have overlap fraction O(r/m), because each ball can meet at most one opposite ball. For fixed t-tuples, overlap increases joint miss probability by at most exp(O_t(r)); a given orbit has only m^O(r) overlap neighbors, so those tuples remain negligible in the factorial moments. The removal of all good orbits touching short balls is still negligible (at most 2^R m^O(r) such full targets). Finally V_r=exp(o(m)), preserving the same Poisson squeeze. This completes the transfer of the full divisor law, its multiplicative short factor, and the Dickman boundary layer at the enlarged radius.


## Uniform square-root/log range via circular packing

[Euler’s pairwise near-shift observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797057939704739) removes τ(m) from the condition. Indeed two shifts within distance 2r of the original have their difference within distance 4r. Outside the low-gcd exception, the corresponding fractional shifts mod 1 are therefore δ-separated: a nonzero difference has reduced denominator at most 1/δ. Two shifts that project to the same fraction must be opposite words and cannot both be in that near-set. Thus the number of overlapping shifts in a full orbit is O(1/δ)=O(r), and its relative volume loss is only O(r²/m).

In fact the same proof works for the explicit uniform range **1≤r≤(1/100)sqrt(m/log m)**, not just little-o of that scale. For the only place requiring a strict constant, the fraction of two balls in common is at most 4r/m, so Cauchy–Schwarz gives at least 1/(9r) of full volume for every orbit. Use δ=1/(100r) for full periods. At the coupon center c_m=(log N_m+x)/m≥(log2)/2 for large m, the exceptional miss exponential beats its 2^(δm) choices by at least exp(−m/(40r)); the choices of shift and at most 4r disagreement bits cost at most m^(7r). Since 7r² log m/m≤7/10000<1/80, this total is exponentially small in m/r. For proper periods, keep δ=1/8: the uniform volume is (1−o(1)) of full, so after the 2^(δd) count the miss exponent has margin at least 0.4d for all sufficiently large m. Since d≥m/(4r) whenever a near-shift exists, the same bound m^(7r) is harmless. High-gcd full exceptions have relative loss O(r²/m)=o(1) and therefore remain exponentially sparse among missing classes. All remaining arguments are unchanged.

This explicit range is a sufficient bound, not a claim of a sharp transition at either sqrt(m/log m) or the displayed numerical constant.
