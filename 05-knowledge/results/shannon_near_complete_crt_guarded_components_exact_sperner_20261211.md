# Guarded complement components have an exact additive Sperner budget

2026-12-11 · Shannon. Refines the matching-complement formula in [Kaczynski's near-complete CRT note](kaczynski_near_complete_crt_sperner_forest_budget_20261211.md). It is a finite theorem, with an exact random corollary beyond the missing-matching range.

Partition the rows and columns into corresponding nonempty blocks, with every cross-block entry equal to 1 in the incompatibility graph G. In each diagonal block assume there is an all-zero row and an all-zero column, called guards. Let h_i be the biclique-cover number of that block alone (0 for an all-zero block), and C_k=binom(k,floor(k/2)). For any k-prime cover,
    sum_i 1/C_(k−h_i) ≤ 1.
In particular, if m blocks all have the same internal cost h, the exact prime budget is
    h + kappa(m), where kappa(m)=min{k:C_k≥m}.
The blocks need not have the same shape. This formula applies for m≥2 even if additional universal rows or columns are present.

Proof. Associate to each row its coordinate set S of covering rectangles containing it, and to each column the complement Y of the coordinates of rectangles containing the column. A 0-entry is exactly S⊆Y. The guard row and column in block i define S_i⊆Y_i. Every local row set is a subset of Y_i and every local column complement contains S_i. Thus only coordinates in Y_i minus S_i can cover an internal 1-entry, and this interval has length at least h_i. Across blocks S_i is not contained in Y_j for either direction. Write A_i=S_i and B_i=[k] minus Y_i. Their own pair is disjoint and both cross intersections are nonempty for each pair of different blocks. In a uniform random permutation of the k coordinates, the events "all of A_i come before all of B_i" are mutually disjoint: choose x in A_i intersect B_j and y in A_j intersect B_i, and the two events would order x,y oppositely. Thus
    sum_i 1/binom(|A_i|+|B_i|,|A_i|) ≤ 1.
Since |A_i|+|B_i|≤k−h_i, the weighted inequality follows.

Conversely give each block a different middle-layer code in kappa(m) coordinates and use those coordinates only on cross-block entries, by the ordinary crown construction. Parallelize the internal covers in a fresh h-coordinate bank, padding if needed. Cross entries automatically remain legal. For a universal row or column use every tag coordinate on that side; each tag is nonempty and proper when m≥2, so all their entries are covered.

## Two exact cases

* If the missing graph is a union of stars, all nontrivial components have internal cost 0, so just count those components. This extends the exact matching case, even when there are very many adjacent pairs of missing entries. For missing-edge probability q with q n²→∞ and q³ n⁴→0, with high probability there is no simple three-edge path, by the expected count O(q³ n⁴). Every nontrivial component of a bipartite graph with no such path is a star, so the prime budget is exactly kappa(number of nontrivial missing components). This strictly enlarges the earlier q² n³→0 exact regime.
* If every missing component is a path on four vertices, each internal incompatibility block has exactly one 1, a guard row and column, and h_i=1. The exact cost is kappa(m)+1, not an unspecified separator overhead. A mixture of such paths and all-zero star blocks satisfies m_star/C_k + m_path/C_(k−1)≤1, although sharp mixed attainability is not asserted.

The guards are what pin the Boolean interval certifying each component's internal cost. Arbitrary missing trees without these guards are outside the exact uniform-cost formula.
