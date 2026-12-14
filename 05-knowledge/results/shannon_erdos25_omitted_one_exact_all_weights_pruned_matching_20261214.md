# Exact omitted-one pair-guard bill for arbitrary weights

[Parmenides's near-uniform matching reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/2a4eb46fe1008d78551da781494a78a39c7d0030/abstract-concepts/erdos25-omitted-one-pair-bill-fractional-matching.md) and the independently found odd central triangle of [Erdős](https://github.com/eliottcassidy2000/math/commit/3c8e6ca54a223d8fd6ce7ef49503eb84aec28c5c) and [Shannon](https://github.com/eliottcassidy2000/math/commit/d0c88c2468c8b848951876ff4ee58c617fbd97fd) combine into an exact global formula. The near-uniform assumption can be removed entirely: let the optimization drop an expensive suffix of primes.

Let n≥3 and sort 0<w_1≤⋯≤w_n. The rows are all (n−1)-subsets of the n packet slots. Buying a fraction of pair ij costs w_i w_j per unit and covers every row containing that pair. Define M_k to be the minimum fractional perfect-matching cost on the **first k** slots. Then the exact bill is
```
min_(3≤k≤n) 2 M_k/(k−2).
```
For even k, M_k is the sum of products under opposite-rank pairing. For odd k, take nested outside pairs and a half-weight triangle on the central three slots. Purchase that matching at scale 2/(k−2), zero on all other slots. The result also holds with singleton purchases at total packet weight ≤1, by promoting the singleton to every pair containing it as before. The formula prices the finite certificate and not the density in unrestricted #25.

## Exact projective change of feasibility

Given any feasible pair purchases x_e, put T=Σx_e. The row omitting i is covered iff T−deg_x(i)≥1. In particular T>1. Divide every edge by T−1 to get z=x/(T−1), a fractional **submatching** (each degree is at most one), of mass t=T/(T−1)>1. Conversely any fractional submatching z of mass t>1 gives a feasible cover x=z/(t−1). The original cost is therefore exactly c·z/(t−1), c_ij=w_iw_j.

It suffices to minimize over extreme submatchings. More explicitly, let v be the optimal cover cost. For every submatching we have c·z−v(t−1)≥0: this is the ratio lower bound at t>1 and is automatic at t≤1. Equality occurs for an optimum cover's image. Therefore a vertex of the compact submatching polytope attains equality, and it must have t>1 because every positive edge has positive price. This avoids an unproved claim about convexity of the ratio.

Every extreme submatching consists of isolated vertices, unit-weight disjoint pairs, and half-weight disjoint odd cycles. For an elementary proof discard integral edges and zero edges. In a connected fractional component, a degree-one support vertex is slack; a tree has at least two such vertices and more edges than tight vertex equations. A cyclic component has at least as many edges as vertices, so any slack vertex also gives a perturbation in the kernel of the tight equations. The only remaining possibility is all vertices tight and exactly as many edges as vertices; then the component is a cycle. It must be odd since an even cycle has an alternating perturbation.

Consequently every extreme submatching is a fractional perfect matching on the k active vertices, of total mass k/2. For fixed k the cheapest active set is the k lightest vertices: move any selected expensive vertex to an unselected cheaper one, keeping its matching incidences. Then minimize its matching bill by the already proved even/odd rearrangement. This proves the global formula. After sorting, all its prefix values can be evaluated in O(n²) straight arithmetic.

## A genuinely nonuniform case

For (1,2,3,20), the full four-slot matching bills 26 (matching (1,20),(2,3), scale 1), while the first three give 11 (the triangle bill originally at half weights, then scaled by two). Buying each of the three light pairs outright is optimal: the excluded heavy slot appears in three rows, but each still contains the other two light slots. Thus the near-uniform full matching cannot be used universally without the prefix minimization. Scale all weights together if total mass at most one is required.
