# Two complementary openings force one good 29-factor

Conditional on existence of a degree-57 diameter-two Moore graph, arbitrary cut recovery with 28 wrong physical edge reports has exact budget **92,625 fixed, 47,154 adaptive** on one board. This uses the [small-shore decoder](arbitrary-cut-recovery-triangle-free-factor-small-shores.md). The new step is to prove the required factor exists, instead of assuming it.

By the [matching and two-factor argument](https://github.com/eliottcassidy2000/math/blob/628201af7c6a2da64d6ede1a8a50cf29da4afe99/research/heraclitus_moore57_single_vertex_general_odd_degree_fault_budget.md), split the graph minus one perfect matching M into two 28-factors. Adjoin M to each. This gives 29-factors F1,F2 whose union is the whole graph. Each is triangle-free by the Moore condition.

Suppose each has an offending cut, say A in F1 and B in F2, each with at most 56 crossing edges and both shores of size at least three. The small-shore spectral estimate forces all four shore sizes |A|,|Ac|,|B|,|Bc| to be at least 1428. In the 2-by-2 table of the two partitions, mark any entry of size at least 714. Every row and column has a mark, so some opposite pair of entries is marked (a 2-by-2 bipartite perfect matching). Call those two vertex sets X,Y. Every edge from X to Y crosses both cuts. Since the two factors cover all edges, e_G(X,Y) ≤ 112.

On the other hand, the nonprincipal adjacency eigenvalues 7 and −8 imply directly, by centering the indicator vectors,
```
e_G(X,Y) ≥ 57|X||Y|/3250 − 8 sqrt(|X||Y|).
```
With both sizes at least 714 this is at least 714(57·714/3250−8)>3,200, a contradiction. Hence one of the two overlapping factors has no offending cut at all.

Use that factor for 47,125 opening reads and the small-shore decoder for at most 29 more. The singleton lower bound also applies to arbitrary cuts, so the result is exact. This proves a structural consequence of a Moore-57 graph, not its existence.
