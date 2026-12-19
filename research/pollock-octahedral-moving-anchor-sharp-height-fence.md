# A moving octahedral anchor preserves the sharp height fence

This combines [Shannon's minimal local index-sum repair](https://github.com/eliottcassidy2000/math/blob/04645da93797ef9c008937e9b16bf793fd563277/research/shannon-pollock-octahedral-minimal-index-sum-repair.md) and [the majorization height fence for five tetrahedra](https://github.com/eliottcassidy2000/math/blob/c6866d9f6ab388725e8f1d5557712e1ea8155756/research/pollock-pinned-cube-sharp-height-fence-and-unit-motion-cost.md). The result preserves finite-prime solvability and the maximum under the real/integer radius constraint *in one chart*. It is not a local-global result.

Write O(x)=(2x³+x)/3, target N=5m³, total index 7m+d, with d=0 if 4|m and d=2 otherwise. Consider seven distinct positive indices in [m−H,m+H], 5≤H≤m−1. The exact maximum tetrahedral-style convexity test for octahedral values is attained uniquely up to permutation at the offsets
```
 −H, −(H−1), −(H−2), d, H−2, H−1, H.
```
The top one, two and three partial sums are maximum by the upper bound and distinctness. The top four, five and six are maximum by subtracting the corresponding smallest allowable offsets from the fixed total. Since O is strictly convex on positive indices, this proves the statement by majorization. In particular exact representation requires
```
 H²+(H−1)²+(H−2)² ≥ (m²−7)/12 − Δ/(4m),
 Δ=O(m+d)−O(m).
```
This maximum crosses the target at the sharp threshold for the *height test*, not necessarily for exact equality. It requires H≥m/6+O(1). For m≥100 the least integer H passing the test is ceil(m/6)+1 if d=0 and ceil(m/6) if d=2. To check, solve for (H−1)²: the lower threshold is m²/36−31/36 when d=0 and (m/6−1)²−91/36−1/(2m) when d=2. The square root lies strictly less than 1/6 below m/6 or m/6−1 respectively, which gives the rounding rule. Small H<5 cannot reach the target at these m.

## The fixed anchors pay a radius penalty; move them instead

If the three reserved indices are m−s,m+d,m+s with fixed s=1 or 3 (as in the local repair), the four companions have total 4m. At H≥5 their maximum is attained by the distinct pairs at offsets ±H, ±(H−1), not colliding with the reserved indices. Thus the left side of the same height inequality is now only H²+(H−1)²+s². In particular the minimum radius passing the height test grows as m/√24+O(1), larger by a factor √(3/2).

Instead select s from the three *outer shell radii* {H−2,H−1,H}. For each of these anchors the other two outer pairs and the singleton give the precise unrestricted maximum above. At the finite primes, the required quartic-chart correction is
```
 G_s = m(m²−7−12s²)/6 − Δ/2.
```
The parity argument from Shannon is unchanged, since every index still sums to 7m+d and O(x)≡x mod 4. At p≥5 the FCC local image is onto. At 3 with m a unit, the three consecutive choices of s include both s²≡0 and s²≡1, so G_s takes two distinct values mod 3 (difference −2m), one a unit. If 3|m there is no restriction at 3. Hence an outer anchor can always be chosen to retain the local repair, and *the same choice* preserves the unrestricted positive, distinct height maximum. Local solutions need not lie in the given short interval, and being below the maximum does not guarantee the target value is hit.

This is the “same mark” test in the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). It preserves the finite-prime progress of the [nonpaired octahedral program](https://github.com/eliottcassidy2000/math/blob/d311dc041e27bc05f63276c9fa127399558a13f4/research/nemenyi-pollock-octahedral-nonpaired-five-cube-pell.md) and avoids a separate large loss from holding the archimedean anchor fixed. The missing step is representation at the prescribed exact height, not another congruence test.
