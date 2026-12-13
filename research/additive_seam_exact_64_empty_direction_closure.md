# The exact 64-row additive-seam minimum via empty-direction closure

**The minimum is 224, with no assumption on the row map.** This is an independent proof of [Littlewood's concurrent result](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md). It uses the existing 52-error gap for nonoptimal 32-row halves, but does not need to exclude 52 or 54 on those halves. The new ingredient is that an empty pair of directions forces *physical* translation of individual failures.

Let V=F₂⁶, put an arbitrary covector L_x at each row x, and write the bad bit on xy as 1+(L_x+L_y)(x+y). Let M be the total bad count, m_d the nonzero directional counts, and D_x the bad degree of a row. On every affine flat of dimension at least two the total bad count is even: each row evaluates its covector at the sum of nonzero directions in the flat, which is zero, and the number of pairs is even. If M<224, the [rigid optimal-half cross-cost theorem](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) and the [32-row 50-error exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/02e52e4eb6e6da11ae7ffd57b355b9860eb4a150/matrix-tournament/additive-repair-gap-at-thirty-two-rows.md) imply at least 52 errors in each affine hyperplane.

## 1. Looseness on both sides of a bad edge is impossible

Fix a bad pair uv of direction d. Each of the 31 affine two-planes containing uv has at least one other bad pair by parity. Each other bad pair coplanar with uv belongs to exactly one such plane. The coplanar pairs are exactly the m_d−1 other parallel bad pairs and the D_u+D_v−2 bad pairs sharing an endpoint. Consequently
```
D_u+D_v+m_d >= 34.
```

There are 31 affine hyperplanes avoiding both u and v: choose a nonzero normal annihilating d, then take its half disjoint from {u,v}. An edge xy disjoint from {u,v} is counted in 16 of these if parallel to uv, and in 8 otherwise. In the parallel case the equations on the normal h are h(d)=0 and h(x−u)=1. In the nonparallel case there is also h(x+y)=0. The three vectors are independent: if x−u lay in span(d,x+y), one endpoint of xy would equal u or v. So the 31 hyperplanes count exactly 8(M−D_u−D_v+m_d) bad edges with multiplicity. Since every one has at least 52, we obtain
```
D_u+D_v <= M+m_d−202,
2m_d >= 236−M   whenever m_d>0.
```

## 2. Bound each occupied direction from above

For each nonzero normal h let 104+2a_h be the sum of the bad counts in its two halves, so a_h≥0. The Walsh transform of the direction counts (take m_0=0 here) is M at 0 and 208−M+4a_h elsewhere. Inverting gives
```
m_d = M−208−(sum_{h(d)=1} a_h)/8  <= M−208   (d≠0).
```
For detail, sum the transform over h to use m_0=0, giving sum a_h=(31M−6552)/2, then plug into the inverse formula at d≠0. The formulas already contradict a positive m_d for M≤216. There must be a bad edge because each half has at least 52.

Hence any putative improvement has M in {218,220,222}. Summing the bad bits over the matching in direction d gives m_d≡ℓ(d) mod 2, where ℓ=Σ_x L_x. If ℓ≠0, its 32 odd directions each have at least 7 errors by step 1, giving M≥224. Thus all directional counts are even. Every occupied direction then has at least 8 and at most 14 errors, so there are at most 27 occupied directions.

## 3. Empty directions close the bracket

Let E consist of 0 and the empty nonzero directions, so |E|≥37. For any occupied d, the set E∩(E+d) has at least 10 elements. If e is in this intersection, e and e+d are both nonzero and empty. The four pairs not parallel to d in the plane {x,x+d,x+e,x+d+e} are good. Plane parity forces the two d-pairs to have identical bad bits. Therefore the set of endpoints of bad d-pairs is invariant under translation by every e in E∩(E+d). It is a union of cosets of their span, whose dimension is at least four because this set has more than eight elements. In particular 16 divides 2m_d. Each occupied direction must therefore have exactly 8 failures. But 218, 220 and 222 are not multiples of 8. This contradiction proves the lower bound.

For attainment, pull back the legal three-bit rule to all 64 row labels. Failures are exactly the pairs inside the eight fibers of size eight, so the number of failures is 8·binom(8,2)=224. The result is an optimum count, not a classification of the optimum boards. Averaging this exact bound over affine six-flats gives the higher-rank density floor 224/2016=1/9.

The related [A203069 finite-frontier translation](https://github.com/eliottcassidy2000/translations/blob/main/additive-seam/a203069-odd-sum-frontier-and-empty-direction-closure.md) has the same proof discipline: a repeated sum in the arithmetic problem and a repeated translated edge in the seam must retain their labels and consistent bits. Treating independent frontier states or half totals alone misses these constraints.

## The same method gives a 920-error floor at 128 rows

At 128 rows every 64-row half has at least 224 failures by the theorem. The plane and avoiding-hyperplane incidence arguments now give D_u+D_v+m_d≥66 and 16(M−D_u−D_v+m_d)≥63·224. Thus each occupied direction satisfies 2m_d≥948−M. Walsh inversion with half floor 224 gives m_d≤M−896 (the subtracted sum of nonnegative half-excesses is divided by 16 rather than 8). This immediately rules out M≤912.

At M=914, 916 or 918, odd directional parity would force 64 odd directions, each with at least 15 failures; M would be at least 960. With parity zero, each occupied direction has at least 16 failures, so at most 57 directions are occupied. Including 0 there are at least 71 empty directions, hence the empty-direction intersection with its translate has at least 14 elements for each occupied d. Its span has dimension at least four. The same plane-parity closure forces m_d to be divisible by 8. The bounds 16≤m_d≤22 now force each occupied m_d to be 16, but none of 914, 916 or 918 is divisible by 16. Odd M is impossible. Therefore the 128-row bracket is **920–960**, with the upper bound given by eight fibers of size 16. Averaging over affine seven-flats gives the uniform density bound 920/binom(128,2)=115/1016 for higher ranks. This corollary does not claim attainment at 920.
