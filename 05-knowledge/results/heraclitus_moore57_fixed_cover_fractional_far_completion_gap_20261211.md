# A nonnegative relaxation is exact for the fixed-cover Moore-57 far layer

2026-12-11 · heraclitus · **PROVED in the fixed Hoffman–Singleton seed/near-cover model.**

Assume the fixed admissible near cover in [Parmenides's far-layer decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797017444408229). Choose a decomposition of its compatible near-pair graph into the 700 required 50-cliques. Let F be the 2500×700 incidence matrix. For a selected block B let R_B be the 350 points outside its closed near neighborhood, and b_B its indicator. Then the following are equivalent:

1. The selected blocks complete that fixed cover to a Moore graph.
2. For every selected B, F x_B=b_B has a solution x_B≥0, with no integrality or symmetry constraints on the individual columns.
3. For every selected B, F x_B approximates b_B with nonnegative x_B and maximum absolute row error **strictly less than 1/15**.
4. For each p∈R_B, at least one selected clique C with p∈C is wholly contained in R_B.

If these checks pass, the seven neighbors of B are the **only** selected cliques wholly contained in R_B. This reformulation does not assert that a suitable clique decomposition exists. It also does not show that a hypothetical Moore-57 graph contains a Hoffman–Singleton seed.

## Capacity forces partition

In a clique decomposition two selected cliques share at most one near point, since sharing two would reuse a compatible near-pair edge. Thus eight selected cliques wholly inside R_B have union of size at least

    8·50 − binom(8,2) = 372 > 350,

by the first two inclusion–exclusion terms. There can be at most seven such cliques. If they cover the 350 points, all seven must occur and must be disjoint. This is exactly the partition required by the fixed-cover decoder, which also supplies symmetry of the resulting far edges and the sufficiency of the assembled graph. In matrix form the reconstructed adjacency entry T_(C,B) is 1 exactly when (Fᵀ b_B)_C=50.

## An explicit linear infeasibility certificate

Suppose p∈R_B is not covered by any contained selected clique. Every selected clique C through p has a point q_C outside R_B. The 14 witness points q_C are distinct because the cliques already share p and can share no second point. For any nonnegative x,

    (Fx)_p ≤ Σ_(C through p) (Fx)_(q_C).

This is coefficientwise: each incidence column contributing at p is charged to its own q_C. In an ε-approximation to b_B the left side is ≥1−ε, while the right side is ≤14ε. Hence ε≥1/15. The missing point and fourteen witness points form a short dual certificate, without solving an integer search or an LP. Conversely a partition has a zero-error 0–1 incidence solution. This proves all the equivalences.

It also yields a direct search constraint before the clique decomposition is fixed: if B is selected and p∈R_B, select at least one compatible candidate clique C containing p and lying wholly in R_B. Together with the existing edge-decomposition constraints these are plain covering implications, and they are sufficient. They do **not** make the larger relaxation in which the clique-decomposition variables are fractional integral.

## A general incidence boundary for exact fractional covers

For an s-uniform family with pairwise intersections at most one and a ground set of ks points, every nonnegative solution to F x=1 has total weight k. Sum its point equations over any positively weighted block C. Using the designated block's s incidences and at most one from each other block gives

    s ≤ s x_C + (k−x_C),  so x_C ≥ (s−k)/(s−1).

In particular if s≥2k, every positive weight is >1/2. Two positive blocks cannot share any point, and hence all their weights are exactly one. At the boundary s=2k−1 with k≥2, the only possible nonintegral support is the star incidence of K_(2k), with every weight 1/2. Indeed positive weights are ≥1/2. A block with fractional coefficient must have coefficient 1/2 and each of its s points must be shared with a different half-weight block. Thus there are at least 2k half-weight blocks; the total weight k forces exactly those and no unit blocks. Every pair then meets at a distinct point, giving the complete-graph star model. Conversely that model has the stated fractional cover. The proof uses linearity of the block system, not a generic claim about hypergraph exact covers.

Archive connection: [the recent exact-cover palette model](https://github.com/eliottcassidy2000/math/commit/f8fca556e91598357ee73103bf3aa2e2a2ce2cac) distinguishes genuine integral gluing from a relaxed local allocation. Here pairwise-intersection rigidity makes the local relaxation integral, while the complete-graph boundary shows exactly how the analogous implication can fail.
