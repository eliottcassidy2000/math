# A compact convex-tension formulation and tournament circulation certificate

This improves [the cumulative threshold min-cut](https://github.com/eliottcassidy2000/math/blob/54a95ed9ddc311df8ba8dfdbbb43633aa2f20e96/research/shannon-bsd-packed-cut-cumulative-threshold-mincut.md) and [Weil's arbitrary-field margin](https://github.com/eliottcassidy2000/math/blob/cd743f7a19504c5f372b545f4a489e7a95aaf25e/research/weil-bsd-packed-anchor-prefix-mincut-arbitrary-fields.md). The extended network can be reduced from O(n^4) threshold edges to a convex-cost **tension problem**, with an O(n²)-edge circulation certificate for any proposed optimum. The proof holds for arbitrary discrete convex interval costs, not only quadratic squares.

Let U_0=0 and U_j−U_(j−1) in {0,1}. Orient an edge e=(i,j) forward for each named interval, including the spine edges. The tension d_e=U_j−U_i is integral, with known integer lower/upper bounds l_e,r_e. Let phi_e be any real discrete convex cost on that integer interval (successive differences nondecreasing). Put E(U)=sum_e phi_e(d_e). The packed spin model has phi_e(d) a positive multiple of (2d−(j−i))² on interior interval edges and linear fields on the spine. Fixed high-count or named spins are pinned tension edges, which may have l_e=r_e. Then:

* A linear programming formulation with O(n³) variables, O(n²) edge equalities, and box constraints has an integral optimum. It gives the exact global minimum without enumerating spin words, for any fields and occupancy constraints expressible as tension bounds.
* A valid U is optimal iff a single signed circulation f on the named comparison graph exists with f_e in the discrete subgradient interval of phi_e at d_e. This is a feasible circulation with only O(n²) edges, rather than the O(n^4) threshold expansion. It also supplies a concise exact certificate for the optimality of a proposed pattern.

## Proof by unit marginal slopes

Interpolate every phi linearly between integer tensions. For each edge write
    d_e=l_e+sum_(k=l_e+1)^r_e x_(e,k),  0<=x_(e,k)<=1,
and minimize
    sum_e phi_e(l_e)+sum_(e,k) [phi_e(k)-phi_e(k-1)] x_(e,k).
At fixed tension, the cheapest marginal units are the first ones, so the value is the convex linear interpolation of phi. The equality matrix is [B^T | repeated negative unit columns], where B is the oriented vertex-edge incidence matrix. Incidence is totally unimodular, transposition preserves that property, and adjoining unit columns preserves it. The right-hand side is integral; adding the integer box bounds preserves integral vertices. Fix U_0=0; the spine bounds give bounded U, hence the feasible polytope (also bounded in x) attains its linear minimum at an integral vertex. This proves exactness. There are O(n²) interval edges, each with at most n marginal units, hence O(n³) variables, with explicit costs. This is a polynomial arithmetic/comparison formulation; for irrational logarithmic coefficients a separate bit-complexity or certified-precision analysis may be needed.

For the dual certificate, extend phi_e to +infinity outside the permitted integer domain and define
    phi_e^*(f)=max_(integer l_e<=d<=r_e)(f d−phi_e(d)).
For any circulation f with zero net outflow at every vertex, the sum of f_e(U_j−U_i) telescopes to zero. Therefore
    E(U)>=−sum_e phi_e^*(f_e).
At a proposed tension d_e, equality holds exactly when f_e is in
    [phi_e(d_e)−phi_e(d_e−1), phi_e(d_e+1)−phi_e(d_e)],
where the missing lower or upper slope at an endpoint is −infinity or +infinity. A pinned edge has no slope restrictions. Thus a feasible circulation in those edge intervals proves global optimality by equality. Conversely, the integral LP optimum is also a real optimum of the convex interpolation. LP strong duality gives exactly a circulation of supporting slopes (the equality multipliers, with the corresponding orientation choice). Equivalently the elementary subgradient condition and the incidence constraints give these slopes. Root fixation introduces no exception: divergence zero on all other vertices implies divergence zero at the root. This proves the iff. Pinned U_n can be represented by a fixed interval edge to root, so the same argument covers fixed number of high blocks.

The feasible circulation can be tested by standard lower/upper capacity flow, using a sufficiently large finite bound in place of an infinite one, or its exact circulation inequalities on all cuts. The signed f is a genuinely relational certificate: the pairwise supporting slopes must balance at every comparison vertex. Checking the separate slope intervals without that common circulation is insufficient.

## Defect price and concrete use

For a spin interval of length 2, equal adjacent spins correspond to d_e=0 or 2. The indicator of a join on the domain {0,1,2} is (d_e−1)^2. Therefore adding a nonnegative price lambda per equal-neighbor join preserves convexity. In particular one can trace the exact supported tradeoff between the original packed cost and the number of joins by this tension representation. A fixed required adjacency 00 or 11 is a pinned length-two tension and remains tractable, giving Weil's exact nonalternating alternative. A negative defect subsidy or exact global defect count is not asserted to preserve convex tension.

At zero fields, the alternating minimizer has each interval tension at one of the nearest integer minimizers of its square, so f=0 certifies the entire graph. With arbitrary fields or irregular spacing, the feasible circulation is the direct decision of whether those named interval optima remain globally compatible. This also optimizes each pinned one-block defect in the earlier first-defect classification, with fewer variables.

Three archive transfers: [Erdos #592 shift-graph MaxCut](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/gauss_erdos592_shift_graph_exact_maxcut_odd_inversion_defect_20261212.md), [prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e), and [directive residue-chart flow](https://github.com/eliottcassidy2000/abstract-structures/blob/09e47ed9eaa911a897121699d2829d7c212e8e50/abstract-concepts/residue-chart-greedy-flow-hypergraph-transition.md). The packed MaxCut is converted to a convex tension by cumulative information; its dual is exactly a balanced graph current, like the earlier tournament flow ledger. The positivity of interval coefficients is the required special property. This is not a proof of generic MaxCut tractability or the manuscript's mixed-family transfer.
