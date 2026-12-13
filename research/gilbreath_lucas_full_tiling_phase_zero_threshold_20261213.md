# Phase-zero locking of optimal Lucas-tiling rejection

Start from the [pair-tiling rejection atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/6f4b4fbc4679b04ef4c55d4e5e9ca829f7916cfc) and the [shell-optimal rejection rule](https://github.com/eliottcassidy2000/abstract-structures/commit/bcc4c3d8e4359acfa0a326a0b59c2689c61dd525). For m disjoint equal AND tiles of length a, XOR their outputs and allow optimal unrestricted weight-preserving pairing. At bias p the signed polynomial per tile is
`P(z)=(1−p+pz)^a−2(pz)^a`.
The previously established rate R=max_{|z|=1}|P(z)| gives M_m, the optimal rejection probability, between R^m and sqrt(am+1)R^m via evaluation and coefficient Parseval. We locate that maximum.

**New rate at fair bias.** Pair tiles (a=2) maximize off phase zero and have rate 1/sqrt(2). For *every a≥3*, phase zero uniquely maximizes and the rate is exactly 1−2^(1−a). Tile length three is the sharp threshold. At any fixed bias 0<p<1, for all sufficiently large tile lengths a, phase zero uniquely maximizes and the rate is exactly 1−2p^a. These are exponential rates for increasing the number of tiles at fixed length, not finite equality of rejection probabilities.

## Adjacent coefficients absorb all phase deviations

Write b_i=binom(a,i)p^i(1−p)^(a−i), so the coefficient of z^a is −b_a. At z=e^(it),
```
P(1)^2−|P(z)|² =
  2 Σ_(i<j<a) b_i b_j(1−cos((j−i)t))
− 2 b_a Σ_(i<a) b_i(1−cos((a−i)t)).
```
Keep the adjacent positive pairs and use 1−cos(kt)≤k²(1−cos t). Thus a sufficient criterion for strict phase-zero locking is
`Σ_(i=0..a−2) b_i b_(i+1) > b_a Σ_(i<a) b_i(a−i)²`.
For each fixed interior bias and large a, a binomial mode is internal, its mass is at least 1/(a+1), and the adjacent mass is at least half the mode mass (by the explicit binomial ratio, which tends to one). The right side is at most a²p^a, exponentially smaller. This proves the fixed-bias large-length statement.

At p=1/2 the sufficient criterion reads
`binom(2a,a−1)−a > a(a+1)2^(a−2)`.
It holds at a=6 (786>672) and propagates. The ratio of successive uncorrected binomials is (2a+2)(2a+1)/(a(a+2)), exceeding 2(a+2)/a for a≥6. Subtracting the updated a+1 maintains that ratio lower bound because 2(a+2)>a+1. The right side grows by exactly 2(a+2)/a.

## The three smaller lengths

Let u=(1+cos t)/2∈[0,1]. For a=3,4,5, expand the scaled gap 2^(2a)(P(1)²−|P(z)|²). It is (1−u) times, respectively,
```
32+32u−64u²,
192+192u+256u²−256u³,
896+896u+896u²+1536u³−1024u⁴.
```
They are strictly positive on [0,1): factor the first as 32(1−u)(1+2u), combine the last two terms of the second as 256u²(1−u), and the last pair of the third as u³(1536−1024u). At a=3 the gap vanishes to second order in 1−u at the maximum, unlike a nondegenerate quadratic peak. For a=2 the known pair calculation gives the distinct maximum.

No bounded-swap matching is asserted for a≥3, and the result does not apply to biased prime marks or to the AMM deadline.
