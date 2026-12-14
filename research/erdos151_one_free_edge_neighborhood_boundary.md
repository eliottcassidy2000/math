# Erdős #151: one unsupported edge costs no extra order

Call an edge **free** if it is in no triangle. Call a vertex set safe if it contains no ambient maximal clique of size at least two. **If G has at most one free edge, maximum degree d≥6, and n≥floor(d²/2), some degree-d open neighborhood can be extended by one nonneighbor to a safe set.** This strengthens the [triangle-supported quadratic bound](https://github.com/eliottcassidy2000/math/blob/e98930c8cbfa50e1edb4ed5a6de3a42706826d7c/research/erdos151_neighborhood_extension_quadratic_boundary.md) at the same order, including when the free edge meets a maximum-degree vertex. In particular, the degree-nine case at order 40 still gives a safe ten-set, with no clique-number restriction. This is a restricted case of [Erdős #151](https://www.erdosproblems.com/latex/151), not the whole conjecture.

The [book-page budget atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9e93be29fdb9d61752e0bdb15e2d6d1eb448d56c/abstract-concepts/book-page-budgets-to-clique-transversals.md) separates free edges from triangle obstructions. The [opposite-reserve accounting](https://github.com/eliottcassidy2000/abstract-structures/commit/36a8e11e503e1f42b7a0e0100fcd03ce1fed6e44) motivates keeping both residual units attached to their coordinate: the graph proof needs their common endpoint, not just their sum.

## If the free edge meets a degree-d vertex

Take that endpoint v, write S=N(v) and U=V(G)∖(S∪{v}), and let x be its free-edge neighbor. In the link F=G[S], x is isolated; the other d−1 vertices have minimum degree one after x is discarded. They send at most (d−1)²−2ceil((d−1)/2) incidences into U. This is strictly less than 2|U|, since 2|U| is at least d²−2d−2 for even d and d²−2d−3 for odd d. Some w in U has at most one neighbor in S∖{x}; hence the common neighborhood contains no adjacent pair. No edge from w to S is free. Every clique in S extends by v, and every clique containing w in S∪{w} is at most an edge and is not maximal. Thus the set is safe.

## Otherwise charge the endpoint, not just the extra incidence

Assume no degree-d neighborhood extends safely. For each such v put S=N(v), F=G[S], e=|E(F)|, and U=V(G)∖(S∪{v}). F has minimum degree one. An exterior vertex is exceptional if it has a free edge into S. There is at most one exceptional vertex, since the sole free edge cannot be internal to S. Write b∈{0,1} for this count. At b=1 let x∈S be the free endpoint there; then deg_G(x)<d by this case's hypothesis. Every ordinary exterior vertex has a link edge in its common neighborhood with v, since otherwise it could extend S safely.

Let D=Σ_(z∈S)(d−deg_G(z)). Let E count exterior surplus: for ordinary w charge |N(w)∩S|−2 and for exceptional w charge |N(w)∩S|. Cross counting gives
```
D + E + 2(e−ceil(d/2)) ≤ 2+2b.
```
If b=1 then D,E are each at least one. The two tight regimes used below have **no** ordinary surplus incidences. For b=0 we use this only when D=E=0. For b=1 it holds whenever D+E≤2, because then D=E=1 and the exceptional vertex has exactly x as its neighbor in S; only x can be degree-deficient.

Two leaf observations sharpen the earlier scalar budget:

1. If an independent set L in the link has all its link neighbors in a disjoint set J, then the outside incidences satisfy cross(L)≤cross(J)+E. At an ordinary exterior vertex meeting J, the difference is at most its common-neighborhood size minus two (one J incidence was subtracted and also excluded from L). If it misses J, then its required link edge uses two vertices outside L. The exceptional vertex's entire incidence is already charged.
2. When there is no ordinary surplus, every ordinary exterior incidence at a link leaf also meets its unique link neighbor. A leaf with a nonleaf neighbor needs at least d−2 minus its own degree deficiency outside incidences, whereas that neighbor has at most d−3. The leaf therefore needs either its own deficiency or an exceptional incidence. In the cases just described this restricts such leaves to **at most one**, the marked vertex x if b=1, and to none if b=0.

## Saturated link shapes are incompatible

For even d, e=d/2 gives a matching. If e>d/2, the budget and the cost D,E≥1 at b=1 force e=d/2+1, and give D=E=0 at b=0 or D=E=1 at b=1. Delete the isolated edges of F. The remaining vertex degree excess Σ(deg_F−1) is two. A cyclic component would use at least three excess units, so any nonempty remainder has a tree on at least three vertices and hence two leaves with nonleaf neighbors. This contradicts observation 2. Thus every degree-d link is a matching.

For odd d, e=(d+1)/2 would give a path on three vertices and isolated edges. Its two leaves send at least 2(d−2)−D exterior incidences; the center sends at most d−3. Observation 1 gives d−1≤D+E≤4, impossible. Hence e=(d+3)/2, again with D=E=0 at b=0 or D=E=1 at b=1. The residual excess after isolated edges are discarded is three. Observation 2 excludes tree components, and a cyclic component must use at least as many excess units as vertices. The only remainder is a triangle. So these links, too, are disjoint unions of cliques.

Finally choose an ordinary exterior vertex w with exactly two neighbors a,c in S. There are at least |U|−E such vertices, since each other exterior vertex contributes at least one to E. Its two neighbors are adjacent. If a has degree d, the link at a contains the induced path v,c,w (there is no edge vw), contradicting the established link shapes. The same applies to c. In the odd case D≤1, so a,c cannot both have degree below d. In the even case D≤3, so at most one link matching edge can have two such ends. Its exterior capacity is at most d−3, whereas |U|−E≥d²/2−d−4>d−3. Both contradictions prove the theorem.

With two free edges the endpoint localization in observation 2 no longer follows from the same budget: distinct marked coordinates could pay for the two leaves of a residual path. The proof above does not rule out that configuration or certify the rest of order 40.
