# A clean anchor forbids every isolated mixed cycle, including squares

Conditional on a hypothetical degree-57 diameter-two Moore graph, choose any balanced 28:28 coloring on each of its 57 rooted leaf branches. A link is clean when its matching carries the sign word to the target word or its negative; otherwise it is mixed. **If at least one branch is incident to no mixed link, the mixed-link graph has no cycle component of any length. In fact every degree-two vertex has a neighbor of degree at least three.** Hence for t affected branches and E mixed links with 0<t<57 we have E ≥ ceil(9t/8), in addition to the usual clean-star bound. This is not an obstruction to arbitrary completions.

This extends [Cauchy's 29-seam proof](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md), whose first step at the equality profile forced square components. Here there is no assumption on the number of clean branches beyond one, and the small denominator of the *physical balanced slot words* eliminates squares too. See [Neményi's cycle-law precursor](https://github.com/eliottcassidy2000/math/blob/e6df4928b9245d087e04177c7e1f610b51ac2268/research/moore57-29-clean-boundary-equality-forces-bisections.md) and the [fixed-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md).

## Gauge at a clean branch

Use direct transport from one clean branch to orient every sign word x_j of length 56; write P_jk for transport k→j. The direct route plus the 55 two-step routes is the all-ones matrix, hence sends a balanced word to zero. Applying this route sum from the clean branch to j shows that the sum of the incoming transported words on only the mixed links at j is a multiple of x_j, because all other contributions are ±x_j.

In particular there is no mixed-degree-one vertex. If j has two mixed neighbors k,l, the two transported words have pointwise sum in {−2,0,2}, and, being a multiple of x_j, its absolute value is constant. Absolute value 2 would imply both transports are clean. Hence the two incoming words are exactly opposite, point by point. In particular the two edge correlations at j have equal magnitude (opposite signs). For any branch pair, its correlation is the dot product of the target word with the transported word divided by 56. Two balanced words differ on an even number of sites, so their correlation belongs to (1/14)Z. Clean means absolute value 1.

## The three-route obstruction, and the triangle exception

Suppose j,k are adjacent in the mixed graph and both have degree two. If their other neighbors are distinct, there are exactly three potentially nonclean routes from j to k: the direct link and the two routes through those other neighbors. Each of the latter consists of one mixed and one clean matching. The correlations of these three routes are each plus or minus the same number a, with a the direct correlation, by the degree-two law at both endpoints. The remaining 53 routes have correlation ±1. The full route sum therefore forces
```
    m a = odd integer,      m ∈ {−3,−1,1,3}.
```
But |a|<1 and a∈(1/14)Z. No such value is possible: m=±1 cannot reach an odd integer, while m=±3 would require a=±1/3, which is not on the denominator-14 lattice. This includes adjacent endpoints in a square.

Thus two adjacent degree-two vertices must have the same other neighbor. If that neighbor also has degree two, they form an isolated triangle. For its adjacent pair, the two-step route through the third vertex exchanges the sign by the pointwise opposition law there, and the other 54 routes are clean. The direct link is now the only mixed route among 56; its correlation would have to cancel an odd integer, impossible. It follows that every degree-two vertex has a higher-degree neighbor.

## Counting

Let U be the number of mixed-degree-two vertices. The higher-degree vertices have total degree 2E−2U. They therefore supply at least U incidences, i.e. 3U≤2E. There are at most 2E−2t higher-degree vertices (each costs at least one degree above two), so U≥3t−2E. Combine to obtain 9t≤8E. For E=30 the [star-degree census](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) and this inequality leave only t=15 (all degrees four) or t=20 (all degrees three) when there is a clean branch; t=57 is a separate problem. For each degree-three vertex the same incoming-word sum is ±x_j (absolute value three would make all links clean), so after orienting its target word by that sign, exactly one of the three incoming words disagrees at each slot. This gives a further exact condition for the cubic profile.
