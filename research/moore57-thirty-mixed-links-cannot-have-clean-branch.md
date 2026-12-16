# Thirty mixed links cannot leave a clean branch

**Conditional theorem.** In a degree-57 diameter-two Moore chart with independently marked balanced halves, if a branch has no mixed matching, there must be **at least 31 mixed matchings**. This eliminates both 30-link clean-anchor profiles, without resolving the all-57-branches-affected case or existence of the graph.

The [clean-anchor denominator test](moore57-clean-anchor-forbids-isolated-defect-cycles.md), together with the [clean-star degree bound](moore57-approximate-block-systems-29-broken-matchings.md), leaves for 30 links and a clean branch only these cases: 20 affected branches all of mixed degree three, or 15 affected branches all of mixed degree four. We use the pointwise binary constraints at the mixed stars.

## Route-sign observations

Write x_j for the balanced word at branch j, orienting all words using one clean branch as anchor. At a fixed affected branch j, for each mixed neighbor k put w_k=P_jk x_k and let R_k be the orthogonal projection of w_k perpendicular to x_j. The R_k are nonzero, and sum to zero. For each clean branch i, let epsilon_k(i) be the sign with P_ki x_i=epsilon_k(i)x_k. Projecting the full route identity from i to j onto x_j perpendicular shows that the epsilon word lies in the kernel of the column bank R.

For any two distinct mixed neighbors k,l of j, the correlation of the route from k through i to l is epsilon_k(i) epsilon_l(i) when i is clean. As the full 56 route correlations sum to zero and each has magnitude at most one, the clean pair sign sum has absolute value at most 56−c, where c is the number of clean branches. In particular when c>28, **no pair of these clean sign columns can have a constant product**.

## A cubic star cannot have more than 28 clean branches

At mixed degree three, the sum of the three incoming words is a scalar multiple of x_j with pointwise values in {−3,−1,1,3}. Absolute scalar three would make all three links clean, so the scalar is ±1. Orient x_j by that sign. Now at each slot exactly one incoming word disagrees with the target. The three disagreement sets are nonempty and partition the fiber. The centered indicators of the three parts have only the constant coefficient dependence (multiply by the target sign to get R, up to the common scalar −2). Therefore each clean sign row is all plus or all minus, contradicting the pair sign bound. In particular the 20-affected profile, with 37 clean branches, is impossible.

## Four-valent case: exactly 42 clean branches forces components K(4,4)

With degree four, the sum of incoming words has scalar in {−4,−2,0,2,4}. Absolute scalar four is incompatible with mixed links. Absolute scalar two gives one disagreement per slot after orienting the target, hence again the partition argument and a constant pair sign. Therefore the scalar is zero.

Consider the clean sign words up to reversing all four signs. There is one constant type, occurring at the anchor. Every nonconstant type must split the four neighbors 2:2: a split 1:3 in the kernel, together with the all-plus relation, would force the singleton projected column to vanish. At least two distinct 2:2 types occur, since a single such type, even together with the constant type, leaves a constant pair sign. At most two can occur: the three different partitions would give simultaneously R_1+R_2=R_1+R_3=R_1+R_4=0, and combining with the all-plus relation would force R_1=0.

There are therefore exactly three types of clean rows. For each type a suitable pair of columns agrees on precisely that type or on its complement. To see this, relabel the two nonconstant types as (++−−) and (+−+−); the three column-pair products (1,4), (1,3), (1,2) respectively separate the constant, first and second types. If n counts one type, the pair sum has magnitude |2n−42|≤14. So each type occurs at least 14 times; all occur exactly 14 times. Every pair of columns has pair sum of magnitude 14.

This saturates the route bound: all 14 remaining routes for each pair k,l must have correlation of magnitude one. In particular the direct link kl is clean. And if some branch had a mixed link to exactly one of k,l, its two-step route would compose exactly one mixed and one clean link and could not preserve the sign line. Thus k,l have identical mixed-neighbor sets. At a vertex j its four neighbors are consequently independent and have a common set of four neighbors, including j. Four-regularity makes that induced K(4,4) the entire component. But 15 affected vertices cannot be partitioned into components of size eight; the remaining 30-link profile is impossible.

These centered-indicator and signed-route tests require actual binary slot markings. See the [previous proof at 29](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md) for the separate rational trace obstruction when no branch is clean at that count.
