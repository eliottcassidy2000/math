# Sparse proper charts have an exact deletion-TV budget at every codimension

Extend the [sharp one-deletion obstruction](https://github.com/eliottcassidy2000/math/blob/0341d969e7092941aef761de59c0e9504e7463a3/research/cauchy-absolute-shtuka-proper-chart-padding-and-sharp-tv-gap.md). Prescribe the same exchangeable binary law on every m-mark chart of an n-mark system, m=n−b, and let p_j denote its total load probabilities. Assume its supported weights are more than b apart. The exact minimum worst-chart TV distance from a global law is given by a fractional knapsack with explicit hypergeometric prices.

For each supported j put

    λ_j = max_K [C(K,j) C(n−K,m−j) / C(n,m)].

The maximum occurs at K=floor((n+1)j/m), clipped to [j,j+b]; when the unclipped ratio (n+1)j/m is an integer, the previous feasible index ties. Indeed the ratio of successive nonzero terms is (K+1)(n−K−m+j)/[(K+1−j)(n−K)], which is at least 1 iff m(K+1)≤j(n+1).

Sort supported weights by decreasing λ_j. Spend one unit of global probability mass, putting at most p_j/λ_j at each j in that order until the unit is exhausted (ties can be arbitrary). If c_j is the mass spent at j, the exact minimum TV is

    1 − Σ_j λ_j c_j.

In particular a support consisting of both endpoints and a single interior weight j separated from them by more than b has distance p_j(1−λ_j). Padding with any finite mass at the all-low endpoint only rescales p_j and cannot remove this obstruction.

## Why no nonsymmetric law improves the price

Symmetrizing any candidate global law cannot increase its maximum over charts, since all prescribed laws are identical after relabeling and TV is convex. A symmetric global law is a mixture over loads K, and deleting b coordinates sends K only to weights in [K−b,K]. Because of the support spacing, such a component contributes to **at most one** desired weight. If c_j is the total global mass aimed at j, its overlap contribution is at most min(p_j,λ_j c_j). There is no reason to spend above p_j/λ_j, and moving budget to an unsaturated larger efficiency always improves the objective. Since Σ p_j/λ_j≥1, the greedy allocation spends exactly one unit. For each j realize its allocated mass using a maximizing global load for λ_j; that load cannot overlap another supported weight, so every bound is attained simultaneously.

For n=2h+1, m=2h, j=h, the efficiency is (h+1)/(2h+1), recovering the known formula. With m=2h even, j=h, and deletion of two coordinates (n=2h+2), the mode is K=h+1 and λ_j=(h+1)/(2h+1) again: of the two deleted slots exactly one must be high. But deleting three (n=2h+3) gives λ_j=3(h+1)(h+2)/[2(2h+1)(2h+3)] when h≥1, with modes h+1 and h+2. For the endpoint-plus-middle application require h>b as stated. This is an exact finite numerical coupling model; it is not an adapted-basis construction or a claim about the special Gaussian filtrations.
