# How many named pair deletions can change the comparison bound?

In the [anchor-free all-but-one remainder construction](https://github.com/eliottcassidy2000/math/blob/997e5632ed6807e23a08ff63646519c7fd344d31/research/erdos-higher-full-ramification-hypergraph-fractional-covers.md#integer-scope-update-from-the-seminar), retain the same site-pair graph G for every comparison degree. Put the one-site problem in the normalization M t ≥ a where M=J−I, the solution t=M⁻¹a is positive, and its strict positive dual is y=M⁻ᵀc. Each kept edge ij requires M(x_i+x_j)≥a. Costs are ∑cᵀ x_i; the comparison value for all pairs was k cᵀt/2.

**Exact graph criterion.** The reduced comparison value is still k cᵀt/2 iff G has a fractional perfect matching (nonnegative edge weights with incident weights summing to one at each vertex). If so, every positive-weight edge of such a matching forces x_i+x_j=t at every optimum. Thus any denominator D forced in t after clearing the demands still divides any common optimal grid denominator, even when individual site loads need not all coincide.

For proof, weight the pair inequalities by that fractional matching and then by positive y. The total is exactly the cost, with all-half assignment attaining equality. Positivity forces every positive-weight edge tight in every coordinate, and invertibility gives the claim. Conversely if no such matching exists, the maximum fractional matching weight is strictly less than k/2 (use vertex capacities one). The dual is the fractional vertex cover, so take coefficients b_i≥0 with b_i+b_j≥1 on kept edges and ∑b_i<k/2. Putting x_i=b_i t improves the original value.

## Sharp number of arbitrary deletions

The minimum number of edges that must be deleted from K_k before its fractional perfect matching can fail is

    min_(1≤s≤floor((k+1)/2)) [ binom(s,2) + s(k−2s+1) ].

Equivalently the values are 1 for k=2,3; 3 for k=4,5; and k−1 for k≥6. A fractional perfect matching is equivalent to an ordinary perfect matching in the bipartite double cover: symmetrize a matching of the cover in one direction, and apply Hall to the doubly stochastic fractional loads in the other. If Hall fails for a set X on one side, set S=X\N(X), using common labels. Then S is independent, N(S)⊆N(X)\X and |N(S)|<|S|. Conversely any independent set with fewer neighbors than its size violates Hall.

Given s=|S| with s≤floor((k+1)/2), creating such a witness costs at least the displayed number of deletions: remove all internal edges and all but s−1 possible neighbors. This exact cost is attained by making precisely those deletions. When s is larger, at least binom(s,2) deletions are needed, which is no smaller than the displayed minimum (for k even the endpoint s=k/2 costs binom(k/2,2)+k/2=binom(k/2+1,2); for k odd the endpoint already costs just its internal edges). The polynomial in s is concave, so it suffices to compare the two endpoints.

Consequently one erased pair changes the value on three sites: the middle of the remaining path can pay the whole comparison, decreasing the cost from 3cᵀt/2 to cᵀt. On four sites the surviving square keeps the cost and denominator but permits unequal opposite shores. On at least five sites with one missing edge u v, assign weight 1/(k−2) to every edge from {u,v} to the other sites and (k−4)/((k−2)(k−3)) to every edge among the others. Every kept edge has positive weight, and the graph is connected with a triangle, so the pair equalities force every site to remain exactly t/2. This is a pair-erasure result for the comparison LP, not resistance of the integer-start problem.
