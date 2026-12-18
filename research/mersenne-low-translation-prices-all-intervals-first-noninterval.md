# Every binary interval is optimal; the first noninterval is exact

Use the [physical cut metric](./tournament-mersenne-physical-trade-distance-and-translation-price.md) for odd m=2h+1≥9 and N=2^m−1. The jump ±2j on exponents has weight w_j=4^j−1; let W=w_h (ordinary cyclic neighbors), U=w_(h−1) (jump ±3), and D=2Σw_j (the singleton price and minimum nonzero price). The previous [strict 4W spectrum](./riemann-mersenne-low-translation-price-spectrum.md) gives the first three intervals.

**All-length extension.** Every cyclic interval, or its complement, has optimal price equal to its named single cut. All h nontrivial interval prices, indexed by the shorter shore length, occur strictly below all noninterval prices. The very next price is 2D−2U, attained only by the binary supports consisting of two sites with exponent gap ±3 (or their complements), with exactly 2m translations at that price. Thus there are exactly h+1 classified bands before any other translations. At 511 sites the five prices are 672, 834, 990, 1020, 1218; each has multiplicity 18.

## All interval cuts are better than any multi-cut route

An interval of shorter length ℓ has price C(ℓ)=2Σ_j w_j min(ℓ,2j,m−2j). Write k=h−j, so the minimum is at most 2k+1. The normalized distribution proportional to w_(h−k) has mean k at most 1/3: successive weights have ratio less than 1/4, so the tail from k=t is at most 4^(−t) times the total. Therefore C(ℓ)≤5D/3<2D. Any route that uses at least two generators has cost at least 2D. The one-generator support is unique by binary expansion (negative means complement), hence the interval price is exact. Strict increase to ℓ=h follows because some jump has shorter circular distance h, and all available weights are positive.

## The first noninterval

Write c_s for the number of edges crossed at jump s. Noninterval supports have c_1≥4. If c_1≥6 their cut costs at least 6W>2D, using Σ_j w_j<4W/3. For c_1=4 and c_3≥4 the price is at least 4W+4U, strictly above B=2D−2U: the remaining weight sum is less than U/3, so B<4W+(10/3)U.

It remains to classify c_1=4 and c_3≤2. If 3 is a unit modulo m, the step-3 order is a cycle; c_3≤2 forces a single interval there. Ordinary step one has shorter distance at least 3 in that order, since 3t≡±1 mod m has no solution t=1,2 for m≥9. The interval crossing formula in that order now forces shorter length exactly two. This means two sites separated by 3 on the original exponent clock.

If 3 divides m, step three has three cycles of length b=m/3. At most one is partial. If the other two cycles have opposite memberships, there are exactly 2b ordinary crossings (each block of three edges contributes two), contradicting c_1=4. If all cycles are full or empty, a nontrivial support likewise has 2b crossings. With the other two cycles uniformly on the same side, take complements if necessary. Then each selected site of the partial cycle contributes exactly two ordinary crossings, so there are two sites on that cycle, adjacent in the step-3 order.

The cut of those two sites is 2D−2U. Since U<W/4 and D≥2W, it is greater than 7D/4 and hence above every interval. It is also below 2D, so no sequence of multiple cuts can beat it. Unique binary supports and their complements give 2m named residues.

Replay: scanning all binary supports at m=9,11,13,15 gives first noninterval costs 1218, 4926, 19770, 79158 and only the stated support orbit at each size.
