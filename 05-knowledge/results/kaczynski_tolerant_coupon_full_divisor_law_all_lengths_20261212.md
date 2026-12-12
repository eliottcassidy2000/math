# The full divisor coupon law survives tolerant coverage at every clock length

2026-12-12. Extends [the radius-r prime/power-of-two result](https://app.slack.com/archives/C0CR5PHT4LR/p1797057718384689), [radius one at arbitrary length](https://app.slack.com/archives/C0CR5PHT4LR/p1797057759757589), and [the rough-odd-part extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797057768871999). Small odd factors can make neighborhoods of **large** proper-period classes touch; this is harmless at the coupon center. The important distinction is between low-gcd and high-gcd near-shifts, not between prime and composite lengths.

Let V_r=Σ_(j≤r) binom(m,j). Choose a bank of iid uniform length-m sign words, and require a hit within twisted distance r of every class. At the rescaled coupon center

    Λ = [2^(m−1)/(m V_r)] (log N_m+x)

with x fixed, the full-coverage probability for either Poissonized or fixed-size draws is

    (1+o(1)) exp(−e^(−x)) ∏_(d proper | m, m/d odd) (1−2^(−d))^N_d,

uniformly in m. Here N_d counts primitive classes of doubled period 2d. This holds for every fixed integer r≥1, and the proof in fact works for r=o((log m)^(1/6)). The multiplicative error applies even on lengths where the whole coverage probability tends to zero.

## Neighbor control split by gcd

For distinct centers x,y, Hamming radius-r balls with nonempty intersection have center distance j≤2r and intersection ratio at most O(r²/m) relative to V_r. To see it, a uniform point of B_r(x) either flips a coordinate among the j disagreements (probability at most rj/m), or if it belongs to the intersection it must have at most r−1 total flips. The latter has probability V_(r−1)/V_r≤2r/m for the range here. Cauchy–Schwarz then gives a uniform lower bound on the union of the 2d balls of a type-d orbit, namely at least c (2d V_r)/r² for an absolute c>0.

Take δ=c_0/r² with c_0 sufficiently small. A nontrivial shift s of a primitive length-d block with gcd(d,s)=g determines a permutation with g cycles and sheet monodromy on each cycle. A word disagreeing with that shift at at most 4r positions is determined by those disagreement positions and one bit per cycle. Hence a type-d orbit having such a near-shift with g<δd is exceptional in a strong sense: there are at most m^O(r) 2^(δd) such words. This kind of near-shift on the full physical word is impossible unless d≥m/(4r), since any discrepancy of the block repeats m/d times. At the specified bank size these exceptional classes have total miss probability exp(−Ω(m/r³)), after allowing the m^O(r) prefactor, by the uniform lower bound and the choice of c_0.

In every remaining orbit, all shifts within distance 4r have gcd≥δd. The reduced denominators d/g are then ≤1/δ, so there are O(δ^(−2)) such shifts, regardless of d. The ordinary second union bound and the intersection estimate give

    |orbit neighborhood| ≥ 2d V_r (1−O(r^6/m)).

When d=m and there is any nontrivial shift within 4r, the total number of these still-exceptional words is at most m^O(r) 2^(m/3). Indeed either s/g is even, in which case the coprime cycle length m/g is odd and at least three, or s/g is odd, in which case every one of the g cycles has odd monodromy and must contain a disagreement, forcing g≤4r. Thus the high-gcd exceptional full orbits also have exponentially small total miss probability. All remaining full orbits are good: they have exactly 2m disjoint radius-r balls and pairwise distance >4r between their own lifts.

## Short and intermediate periods

Use the cutoff R=m^(5/12). Two distinct words from periods d,d'≤R have physical Hamming distance at least m/lcm(d,d')≥m^(1/6). Indeed both d,d' have the same dyadic part as m; the disagreement indicator repeats with period lcm(d,d') (the corresponding antiperiodic shifts have the same sign). So every short-period ball is disjoint across words, and the independent Poisson coverage factor is exact for periods ≤R.

For R<d<m one has d≤m/3. Apart from the already handled low-gcd exception, the total expected misses there are bounded by

    m^o(1) · m^(1/3)/R = m^(−1/12+o(1)).

To see this, use N_d≤2^d/(2d) and the near-full neighborhood bound. The resulting term is O(m^(d/m) exp(O(r^6 d/m))/d); r^6=o(log m) absorbs the extra factor into m^o(1), and the number of divisors is subpolynomial. The exact-hit short product itself is m^(−o(1)), since its negative log is bounded by a constant plus half the reciprocal sum over divisors, which is at most O(1+log τ(m)) by comparison with the first τ(m) integers. Thus the omission of intermediate misses is negligible even *relative* to that product.

## Good bulk and independence

At most 2^R m^O(r) full orbits have a ball meeting one of the short-period balls. Remove them from the good bulk; their total miss probability is exponentially small. All remaining good bulk miss indicators are independent of the short-period coverage event under Poissonization. A given good orbit has at most m^O(r) neighbors with overlapping neighborhoods (inspect all lifts within distance 2r). For any pair of good orbits, each radius-r ball in one meets at most one in the other, since the other orbit's centers are >4r apart. Thus the pairwise overlap of their neighborhoods is O(r²/m) of the full volume. For a fixed tuple of t good orbits, joint miss probability is at most N_m^(−t) exp(O_t(r²)); the tuples with any overlapping pair number at most N_m^(t−1)m^O_t(r), so their total contribution vanishes. All other tuples are independent. Factorial moments give Poisson(e^(−x)) bulk misses.

The short factor at d≤R is the exact endpoint product at this rescaled time, because a short orbit has 2d V_r opportunities. Its ratio to the displayed short product with 2^(−d) is 1+o(1) by the same reciprocal-divisor estimate (for d≤R the change in its log is O(τ(m)log m/m); omitted d>R contribute o(1)). This proves the formula. Fixed-size sampling follows by monotonic squeezing between Poisson means with x shifted by ±2^(−m/8). Since V_r=exp(o(m)), the mean differences dominate Poisson fluctuations exponentially and the bracketing failure is negligible compared to the subpolynomial short factor.

In particular the [sharp hard-edge powers and Dickman crossover](https://github.com/eliottcassidy2000/math/commit/6a2366b73c7a13342819437d7da1f9270583b218) persist after dividing the bank size by V_r. At boundary-layer coarse times c=log 2+y^(−s) on primorial lengths, the same short/large split applies: the large good bulk is saturated, closures of short balls are exactly disjoint, and the intermediate error remains polynomially small in m compared to the short probability. Here the metric is the completion flip metric, which agrees with unrestricted tournament distance on the locus by [Hadamard's isometry](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720).
