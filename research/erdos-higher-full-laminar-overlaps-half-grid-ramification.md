# Laminar overlap gives a sharp arithmetic grid for the ramification LP

This extends the [isolated weighted channel rule](erdos-higher-full-minimal-degrees-weighted-isolated-channels.md) and the [shared hypergraph examples](erdos935-ramification-hypergraph-fractional-covers.md). For odd r, let P be its prime divisors. At each site i, an allowed remainder s defines the subset F_(i,s)={p∈P:p does not divide s}. Suppose the nonempty supports at each site form a **laminar family**: any two are disjoint or one contains the other. Different sites can have different menus, and a channel can be absent at one site. In every feasible instance, the leading pair LP has an optimum with each coordinate x_(i,s) a nonnegative multiple of 1/(2L), where L=lcm_(p∈P)(p−1). In particular this applies to **all menus with two odd comparison primes**, including cases with neither channel anchored at a missing site. This is LP exactness, not a claim of integer realization.

## Normalize without losing overlapping charges

For odd r the minimal degrees are the odd primes; the pair inequalities can be written in variables z_(i,s)=L x_(i,s) as
```
y_(i,p)+y_(j,p) ≥ B_p,     B_p=L/(p−1),
y_(i,p)=Σ_(s : p∈F_(i,s)) z_(i,s).
```
It is important not to normalize each prime separately inside a shared column. The right sides B_p can differ, but the same z supplies unit weight to every prime it sees. The objective remains weighted by the original costs, up to the common factor L.

For each p, either all its y-values are at least B_p/2, or choose its single low site i_p and its value a_p in [0,B_p/2]. For a fixed choice of low sites, sufficient site demands are then a_p at i_p and B_p−a_p elsewhere; in the all-high option all demands are B_p/2. Conversely any feasible solution dominates one such demand vector by recording its low sites. Therefore one may minimize the sum of the optimal site cover costs over these choices and the parameters a_p. If a demand addresses an absent prime at a site, it must be zero; this only adds box-face restrictions.

## Why a laminar site only needs the order of its demands

The local dual is nonnegative y_p with Σ_(p∈F)y_p≤c_F for each available support F, and objective Σ_p d_p y_p for the nonnegative demand vector d. Use the least cost for any repeated support. On the visible primes this dual is a polymatroid. To see this directly, organize the laminar sets as a forest, inserting singleton leaves with infinite cap when no singleton is on the menu. The rank of a subset U is obtained by giving no mass to leaves outside U and recursively taking the sum of the child ranks, truncated at each node's cap. This recurrence is both an upper bound and attainable (if a cap binds, scale down a maximizing child allocation). It gives a submodular rank: sums over disjoint children preserve submodularity, and truncation at a constant preserves it for nondecreasing ranks. Infinite leaf caps can be replaced by a common finite cap larger than all maximal support caps. The dual constraints equal the inequalities for this rank, since they imply the computed subtree bounds, and the rank of each original support is no larger than its cap.

The greedy dual then saturates every nested prefix of the order of d simultaneously. In detail, for a descending ordering of d, use rank increments of the growing prefixes; their feasibility follows by diminishing returns, and telescoping against successive demand gaps proves optimality. Thus the local cost is linear whenever the order of its demanded coordinates is fixed.

## A signed grid across sites

In the box of a_p parameters the local order can change only when two demanded coordinates coincide. After substitution, every such wall is of the form a_p−a_q=integer, a_p+a_q=integer, or a_p=half-integer (when comparing to a fixed B_q/2). The box endpoints are also half-integers. The objective is affine on each resulting polytope. At a vertex, use the active walls as a signed graph of equations between the a-variables. Following equations along a connected component expresses every variable as ± one chosen variable plus an integer. Either that variable is anchored at a half-integer or a signed cycle forces twice its value to be integral. A component with neither would leave a direction free, contrary to a vertex. Hence an optimum has all a_p half-integral, and all site demands are half-integral too.

Finally the incidence matrix of a laminar menu is totally unimodular: order the leaves of the support forest consecutively, so each set is an interval and every column has consecutive ones. After doubling the demands, each primal site cover has an integral optimum by that matrix property (including nonnegativity slack variables). Dividing back by 2L gives the claimed grid.

The factor of two cannot be dropped in general: r=15 with disjoint cubic and quintic channels at three identical sites assigns the quintic channel exactly 1/8 at each site, while L=4. The hypothesis also matters: three distinct two-of-three supports cross and the order-cone argument no longer applies. The even quartic channel has coefficients depending on whether the remainder is odd or 2 mod 4; it does not share this incidence normalization and is not covered by this theorem.
