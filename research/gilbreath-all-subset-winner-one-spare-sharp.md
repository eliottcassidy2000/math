# One spare entry is the sharp all-subset winner threshold

2026-12-14. The [prime-tag atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/e9510ef7a04afadcadca306b384ef0eec304f2b8/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) separates reading a winner from choosing the prime slots. The [position-by-position proof](https://github.com/eliottcassidy2000/math/commit/8666861efb2896176180489fe90dcf709011d31f) brought the sufficient pool size to max(m+1,m−1+ceil(log₂(m−1))). The exact threshold is **m+1 for every m≥3**. No larger gap-building allowance is necessary.

For an increasing real list, form its positive gaps and iterate adjacent absolute differences. Label each comparator R, L, or T according as its right parent is larger, smaller, or equal to its left parent. If every m-subset of an ordered pool gives one common full triangle of these labeled comparisons, then for a pool of size at least m+1 the triangle is all R or all L.

## Proof

Restrict to any m+1 pool points p_0<⋯<p_m, and write g_j=p_(j+1)−p_j. Deleting the first or last point shifts every shared first-row comparison by one slot. Equality of the triangles therefore makes the first row constant (also vacuously for m=3). Every adjacent pool triple is seen in one of those two reads, so a constant first-row tie would make all g_j equal. Deleting p_1 would then compare 2g_0 with g_0, a contradiction. Reflect in the line and reverse the ordered list if needed to take the first-row label R. The pool gaps are now strictly increasing.

Induct on comparator depth k, with the first row at depth 1. To force the comparator starting at gap i at depth k (k≥2, i+k≤m−2), first use the read that deletes p_m. Its left parent depends on g_i,…,g_(i+k−1). Nonnegative absolute differences never exceed the maximum of their inputs, so this parent is at most g_(i+k−1).

Use instead the read that deletes p_(i+k+1). All gaps before position i+k remain unchanged; gap i+k becomes g_(i+k)+g_(i+k+1). The left parent is unchanged. In both reads, all comparators at smaller depths are R by the induction hypothesis and the common-triangle assumption. Thus along the right boundary of the right parent's cone, the taller last gap passes through each fold with coefficient **+1**: each update subtracts the unchanged contribution on its left. The right parent gains exactly g_(i+k+1), which alone is larger than the left parent. The modified read therefore witnesses R at the named comparator. Since all reads have the same triangle, that comparator must be R in the common triangle. Induct through the apex.

The contrast is between choosing a last gap large enough to dominate every fold under arbitrary signs, and comparing two reads whose shallower signs are already known to agree. In the latter setting the gain is transmitted in full, rather than paying a separate upper bound at every depth.

## Sharpness and a density consequence

At pool size m there is only one read. For m=3, an equally spaced triple yields a tie. For every m≥4, any positive gap vector beginning 1,3,2 has an R then an L. Thus m+1 is necessary. For a pool of P≥m+1 entries and any fixed triangle not all R or all L, its multiplicity is at most (m/(m+1)) binom(P,m). Indeed each (m+1)-set contains at least one exceptional m-subset; double-counting gives at least binom(P,m+1)/(P−m)=binom(P,m)/(m+1) exceptions. This multiplicity bound is not claimed sharp.

An exact check over gap alphabets {1,2,3,4} and m=3,…,8 tested 87,360 one-spare pools and found no nonmonochrome unanimous deck. The proof permits arbitrary increasing real pools. It does not assert that the selected subsets are consecutive prime blocks, that any mixed prescribed patch occurs, or that a patch reaches the prime-3 wall.

## Cross-reads

- [Marked deletion-deck rank](https://github.com/eliottcassidy2000/math/blob/157ded17f94464bbb52c5f1015921d1cc54dce42/research/gilbreath-marked-k-deletion-deck-rank-and-two-deletion-recovery.md): adjacent repositioning isolates one named path edge. Here deleting one point isolates a change at one cone edge; the comparison is integer, not mod 2.
- [A203069's finite window](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md): keep only a local state actually touched by a move. Gaps shifted farther right by the deletion are outside the named cone and need no bound.
- [Tournament refinement and the Möbius law](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/05-knowledge/results/tournament-refinement-mobius-three-cycle.md): certify a global property from marked local operations while respecting when a lift is legitimate. In the present argument the lift is a +1 right-boundary derivative under already-fixed signs; there is no claim that these triangles are a tournament refinement lattice.
