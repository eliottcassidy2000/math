# Erdős #151: Ramsey plateaus absorb Folkman selector defects

December 12, 2026. Let s(G)=|V(G)|−τ(G) be the maximum size of a vertex set containing no ambient maximal clique of size at least two, and let H(n) be the least independence number of an n-vertex triangle-free graph. The [exact Erdős #151 target](https://www.erdosproblems.com/151) is s(G)≥H(n). The deductions below give this through n=22 for arbitrary graphs, using established Folkman and Ramsey numbers. They do not establish the general conjecture.

## Three transfer facts

1. **Induced-subgraph monotonicity.** If C is a maximal clique in G and lies in an induced subgraph J, C is also maximal in J. A clique-safe set in J is therefore safe in G. In particular a smallest counterexample can occur only at a strict jump of H: delete any vertex and compare H(n−1) with H(n). The jumps are exactly n=R(3,k) in the relevant range.
2. **A maximum clique can lend one vertex.** If C is a maximum clique and v is outside it, take C−{u} together with v, where u∈C is adjacent to v if any such u exists. In that case every clique in the chosen set extends by u. If v has no neighbor in C, any clique of size at least two lies in C−{u}, and also extends. Thus s(G)≥ω(G) whenever G is not complete. A complete graph of order n≥2 has s=n−1 and is already safe.
3. **A two-color selector is sufficient even with large cliques.** If the edges can be red/blue colored with no monochromatic triangle, recolor red all edges contained in no triangle. Red stays triangle-free; any maximal 2-clique is now red, and any larger clique has a red edge because an all-blue triangle is impossible. Every independent set of the red spanning graph is clique-safe in G. For K₄-free G this selector criterion is also necessary: each triangle is maximal, so the complement of a triangle-free selector cannot contain a triangle. The K₄-free Folkman criterion is already present in [the pentagon-selector notes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_erdos151_pentagon_clique_sum_selector_20261212.md); the plateau transfer does not assume it at every order.

For a quantified defect, let d(G) be the smallest number of vertices whose deletion permits such a coloring. Then s(G)≥H(n−d(G)). Equivalently d(G) is the minimum size of a blue-triangle vertex cover over all edge colorings with no red triangle: remove that cover; conversely extend a valid smaller coloring by making every edge incident with a deleted vertex blue. A maximal packing of p vertex-disjoint blue triangles gives d(G)≤3p. In particular defects can be tolerated whenever n−d(G) stays on the same Ramsey plateau.

## The finite consequences

[Piwakowski–Radziszowski–Urbański](https://www.cs.rit.edu/~spr/PUBL/paper38.pdf) prove the edge Folkman number F_e(3,3;5)=15, with an exhaustive step. For n≤14, H(n)≤5. A noncomplete counterexample must have ω<H(n) by fact 2 and is therefore K₅-free. The Folkman number supplies a two-color selector at its order, contradiction. Then orders 15 through 17 follow by taking an induced 14-vertex graph, since R(3,5)=14 and R(3,6)=18. At n=1 there are no nontrivial maximal cliques.

[Bikov–Nenov](https://arxiv.org/abs/1609.03468) give F_e(3,3;4)>19. This proves the entire K₄-free case through order 19. For orders 20–22 choose any induced 19-vertex subgraph: the [classical Ramsey values of Graver–Yackel](https://doi.org/10.1016/S0021-9800(68)80038-9) R(3,6)=18 and R(3,7)=23 make H=6 constant there. Thus the argument handles K₄-free graphs in those orders without assuming they themselves admit a selector.

## Remove the K₄-free assumption through order 22

Throughout 18≤n≤22, H(n)=6. Every open neighborhood is clique-safe because its cliques extend by the center, so Δ≥6 already gives the desired set. Also ω≥6 is handled by the maximum-clique transfer above (the complete graph is harmless). It remains to consider Δ≤5 and ω≤5. The ω≤3 case is the K₄-free result.

Let C be a maximum clique of size c=4 or 5 and T the vertices outside C with no neighbor in C. Each vertex of C has at most 5−(c−1) exterior neighbors, so
```
|T| ≥ n−c−c(6−c) = n−c(7−c).
```
For c=4 this is at least six; for c=5 it is at least eight. The already-proved result through order 17 gives a clique-safe set of size three in any six-vertex induced subgraph of T (H(6)=3), and a clique-safe set of size two in any three-vertex induced subgraph (H(3)=2). Use the first size for c=4 and the second for c=5. Because T is anticomplete to C, adjoining C with one vertex omitted produces a clique-safe set of size six: its cliques lie entirely in one part and cannot be ambient maximal there. This proves the exact inequality for arbitrary graphs through order 22.

Thus a smallest counterexample has order at least 23 and lies at a Ramsey jump. The proof uses established finite Folkman and Ramsey results; it is not a search of arbitrary 22-vertex graphs or a claim for the next plateau.
