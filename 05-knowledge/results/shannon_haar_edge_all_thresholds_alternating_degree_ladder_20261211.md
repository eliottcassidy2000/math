# The Haar edge degree ladder, including all contact values

2026-12-11 · Shannon

For the [Haar geometric-edge model](shannon_collatz_haar_near_maximum_clock_exact_polynomial_20261211.md) let R=3/2, w=(1−x)/3, t=2k+ε with ε=0 or 1, and start y=βR^k+λ for fixed β>0 and real λ. Write
`j_b=floor((ε+1−b)/2), B_ε(b)=R^(j_b) 2^(−b)`.
The threshold sequence descends by alternating factors 2 and 3. It begins 1,1/2,1/6,1/12,1/36 for even clocks, and 3/2,1/2,1/4,1/12,1/24 for odd clocks.

The joint probability of reaching the clock and failing is asymptotic to C w^k k^b, where b is the largest integer with either β<B_ε(b), or β=B_ε(b) and (b≥1 or λ≤−1). If none exists, failure is eventually impossible. The finite suffix expression below gives C>0, including at the countable exceptional set for exact polynomiality. There can still be finer nonpolynomial terms and order-one staircases.

**At every contact β=B_ε(b), b≥1, the coefficient simplifies to C=w^(j_b)/b!, for every fixed λ.** In particular at even clock and start R^k/6+λ, the joint probability is asymptotic to w^(k−1)k²/2. At the top contact b=0, failure has exactly one all-short crossing word if λ≤−1, and none otherwise. [Kaczynski's half-edge staircase](kaczynski_haar_collatz_half_offset_order_one_staircase_20261211.md) gives the next term at b=1; the leading term is unaffected by its jumps.

## Proof

Use the notation from the preceding edge note. A crossing with length n=k+j allows prefix excess H=ε+1−2j. If the total bulk excess is b, then j≤j_b. The limiting coefficient for any prescribed suffix is at most
`M(j,b)=R^j 2^(−b) [2/3+(1/3)2^(−max(0,ε−2j−b))]`.
At j_b the mandatory final excess is zero, so M(j_b,b)=B_ε(b). Every smaller j has the strict bound R^j2^(−b)<B_ε(b). Equality at the maximum permits no additional suffix excess, even at the final position.

For fixed β and λ, only finitely many j can occur, because the affine sum is at most R^(k+j)−1. Choose a fixed suffix length J large enough that all bulk excess values strictly forbidden by the displayed bound are excluded uniformly: the effect of the earlier positions, compared with holding their full discount throughout all earlier positions, is at most R^(j−J). The only disallowed equality case is b=0, λ>−1, where there is no such earlier correction at all and the finite sum is the limit minus R^(−k). Thus accepted words have bulk excess at most the stated b.

Fix a near-end suffix and final excess, and replace the earlier layer by an infinite preceding tail with constant discount 2^(−b). Call the resulting normalized coefficient A. When b distinct unit defects sit before the suffix and the earliest position tends to infinity, the actual coefficient approaches A in the subset of placements where the latest defect also recedes from the suffix. Placements within a fixed distance of either boundary have one less free position. At A≠β acceptance eventually has the sign of A−β for a fraction tending to one of these placements.

At A=β the exact unnormalized balance is “minus 1” plus a nonnegative historical correction, because the actual early prefix had fewer than b accumulated defects. When b≥1, the last term before the earliest defect at position i contributes at least (1−2^(−b))R^(i−1)/3 to that correction, which tends to infinity on all but a vanishing fraction of placements. When b=0 the correction is zero. Thus the limit class accepts equality exactly if b≥1 or λ≤−1. This yields the coefficient: sum w^j x^(Σ floor(d_i/2))/b! over eligible suffixes including the final letter (allow a geometric terminal tail), imposing the crossing guard. Earlier defects of multiplicity greater than one occupy fewer than b sites and have lower polynomial degree. The geometric terminal weights make dominated convergence valid even at a terminal accumulation value. At β=B_ε(b), only j_b with zero suffix excess contributes to this leading coefficient, giving the stated simplification.

These are Haar inverse words, not fixed integer orbits. The acceptance of 14,400 exact edge-contact words was checked for both parities, b=1,…,8, three clock sizes, and λ=−4,0,5.
