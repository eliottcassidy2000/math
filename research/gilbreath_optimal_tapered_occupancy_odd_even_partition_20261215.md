# Optimal odd and even tapered allocations for two marked Gilbreath exits

The [twenty-block taper](https://github.com/eliottcassidy2000/math/blob/a28fc394d9fef290f1c0d111d8e21d7ddcf0653b/research/gilbreath_two_actual_composite_exits_tapered_twenty_block_sieve_20261215.md) reduces the partitioned-sieve parameter to 45(r−1)+1 using six binary marking primes. Allowing one more marking prime gives a provably optimal choice among **all ordered allocations in which every coarse block can itself hold r−1 fine bins**. Odd numbers of blocks also have an exact formula, important for the 17-private-prime and 21-projective-plane designs.

Let R=r−1≥1, and take n≥2 ordered blocks of fine-bin capacities c_i≥R with total exactly 8m+1. A bad occupancy has no occupied interior block with at least r bins. If its extreme occupied blocks are i<j, then its maximum possible occupancy is
```
c_i+c_j+(j−i−1)R.
```
This bound is attained by taking the two extremes in full and every intervening block at R. A one-block occupancy cannot give a stronger maximum. Thus all the displayed costs must be ≤m, and the extreme pair (1,n) alone forces m≥nR.

**Even case, n=2l.** The opposite-end pairs give total capacity at most lm−l(l−1)R. For m≥nR this is attained with two balanced ramps. Number the left blocks by distances t=0,…,l−1 from the midpoint, likewise the right blocks. Give them capacities A−tR and B−tR, where A=floor(m/2), B=ceil(m/2). Opposite-side costs are exactly m, and same-side costs are at most 2 max(A,B)−R≤m. Thus, for l>8, the exact m threshold is
```
max(2lR, ceil((l(l−1)R+1)/(l−8))).
```

**Odd case, n=2l+1.** Let C be the center capacity. For each pair of opposite blocks at distance t≥1 from the center, their sum is at most the lesser of m−(2t−1)R and 2m−2C−2(t−1)R (use the constraints with the center for the second term). Summing gives
```
C+lm−l²R + l·min(0,m+R−2C).
```
This is maximized over integral C at A=floor((m+R)/2). To attain it, set B=ceil((m+R)/2), give the center A, and set left and right capacities to A−tR and B−tR respectively. All are at least R since m≥(2l+1)R. The opposite-side cost is m, and the center-to-right cost is m; the other costs are smaller. The exact threshold for l≥8 is
```
max((2l+1)R, ceil(((2l²−1)R+2)/(2l−15))).
```
For both parities, if the maximizing construction overfills 8m+1, trim bins arbitrarily above the floor R. All the constraints are monotone under trimming, and the available floor total is ≤8m+1. No n≤16 is feasible from these capacity bounds.

**Global optimum in this scheme.** At 30 blocks use l=15 to get m=30R+1. Every even n≤30 requires at least this much since l(l−1)−30(l−8)=(l−15)(l−16)≥0; every odd n≤29 requires at least this much since 2l²−1−30(2l−15)=2(l−15)²−1>0. For n≥31 use m≥nR≥30R+1. All threshold constructions were checked directly on all endpoint pairs for R=1,…,200 and n=17,…,70 (10,800 instances). The lower bound does not rule out gains from allowing sub-R coarse blocks or using extra facts about the sieve's occupation pattern.

**Pass back to actual primes.** Seven binary CRT marking primes have binom(7,3)=35 constant-weight labels, plenty for 30 blocks. Distinct equal-size labels force both ordered reflections to hit a marking prime. In the [logarithmic-height partition construction](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md), replace the capacity profile and fit thirty intervals of fixed small relative widths in the protected window. The candidate count k and all marks are fixed before X grows. The [Banks–Freiberg–Maynard theorem, part 4.3(i)](https://arxiv.org/pdf/1404.5094#page=10) then supplies at least m+1 occupied fine bins under the same squarefree CRT hypotheses. Everything else (actual neighbors, collar heights, and the two composite vetoes) is unchanged. If the four-divisor projective-plane marks are desired instead, use all 21 lines as blocks: the new parameter is ceil((199R+2)/5). For the 17 one-private-divisor blocks the threshold is 127R+2. The [height decoding construction](https://github.com/eliottcassidy2000/math/blob/a29b1d256611c1e1248aa5e4b173d24ecfb855a5/research/gilbreath_logarithmic_collar_height_decodes_private_neighbor_marks_20261215.md) can use either tapered profile because interval length can be shrunk after choosing k. Nothing here gives a growing-r estimate or the wall from 2.

The [translated-address fold](https://github.com/eliottcassidy2000/abstract-structures/tree/main/translated-address-fold) distinguishes geometric separation from address markings; the [folded collar translation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/sharp-coupling-free-collar-residual.md) suggested treating the two extremes as a joint certificate. The [Gilbreath problem card](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) keeps the local and wall claims separate. The [21 index](https://github.com/eliottcassidy2000/numerology/blob/main/21/README.md) has an unrelated Golay family and was used only as a prompt to check odd occupancy rather than round up to an even number of blocks.
