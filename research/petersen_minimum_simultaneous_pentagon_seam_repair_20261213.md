# Four Petersen seams are necessary and sufficient to repair every pentagon

Ramanujan’s [physical ternary transport](https://github.com/eliottcassidy2000/math/commit/d12080e157ce58a74a3521579ff6958fd99ec9d9) repairs a single pentagon by changing one edge matching. Starting from the atlas [curvature versus adjacency](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md), the new question is to repair *all twelve* pentagons of the same base K₅ at once. The states stay the 15 near-perfect matchings of K₅ marked by the omitted label, identified with the Petersen edges and the 15 Hamilton tilings in the cyclic five-tournament. One edit replaces the complete bijection between the two three-state fibers over one base edge; the reverse direction remains its inverse.

**The minimum is four edits.** There are exactly **60 labeled minimum repairs**: ten complementary 2|3 cuts, and six repairs on the four internal edges of each cut.

## Global parity forces exactly four seams at the minimum

The physical product of pairing permutations on every pentagon is odd. Therefore the set F of parity-changing replacements meets every pentagon in an odd number of edges. In binary notation b=1+1_F then sums to zero along every pentagon. Swapping two adjacent vertices in a Hamilton cycle and adding the two cycles modulo two produces a 4-cycle; every 4-cycle can arise so. Thus b has zero sum on every quadrilateral. Two triangles sharing an edge then have the same b-sum, by taking their difference. All triangles are linked under this comparison in K₅. Their common sum is zero because a pentagon is the binary sum of three triangles. Hence b is a vertex cut: fix a root and integrate b on root edges, using the triangle equations for the other edges.

It follows that F is the complement of a cut. A cut in K₅ has at most six edges, with equality precisely at a 2|3 split; hence at least four matchings must change. At four, all edited seams are parity-changing and the six cross seams remain exactly physical.

## Exactly six choices on each optimal cut

Take the two-vertex shore to be u₀,u₁ and the other v₀,v₁,v₂. After the parity correction, relabel fiber orientations so all edge transports are even, and read them as shifts in Z/3. Gauge the shifts on u₀→v_i to zero, then make the u₁→v₀ shift zero by one more gauge. The three shifts on u₁→v_i are distinct: pairwise differences measure the unedited physical 4-cycle holonomies, which are all nontrivial 3-cycles. Thus index the v_i so these shifts are i. Let x be the shift on u₀→u₁ and y_i that on v_i→v_(i+1), with indices cyclic modulo three. The four edited matchings may now be chosen freely among the three shifts.

A pentagon on which u₀,u₁ are nonadjacent has, up to reversing, the form u₀,v_i,u₁,v_j,v_k,u₀. Its total shift is k−j+y_(j→k). Taking j→k cyclic shows that every y_i must be 0 or 1. A pentagon on which u₀,u₁ are adjacent reads, in its two directions around the three consecutive v labels, either
`x+i+y_i+y_(i+1)`, or `x+i−y_(i−1)−y_(i−2)`.
All must be nonzero. A constant y word forbids all three x values. For the representatives y=(1,0,0) and y=(0,1,1), in both cases the forbidden x values are exactly 0 and 2, so x=1. Rotating the indices transports this condition and gives one valid x for each of the six nonconstant binary y-words. These are all assignments; reversing a pentagon negates its shift and does not affect connectivity. Since a nonzero ternary shift is a 3-cycle, each base pentagon now lifts to one 15-cycle. There are ten possible cuts, and each repair identifies its cut by its four changed edges, so the count is 60.

## The parity signal at larger odd orders

On 2m+1 labels, the same physical swap acts on the (2m−1)!! near-perfect matchings of the remaining 2m labels. A transposition fixes (2m−3)!! pairings (those pairing the swapped labels together), so its sign in the pairing permutation is (−1)^(m−1). Hence the parity lower bound returns whenever the odd base order is 1 mod 4: a simultaneous connected repair of all Hamilton cycles must change parity on the complement of some cut, costing at least binom(n,2)−floor(n²/4). The cycle-space proof is unchanged: adjacent swaps give all 4-cycles and a Hamilton cycle is the sum of an odd number of triangles. At order 7 the sign obstruction disappears, but the physical simple-lap product still has order at most six and therefore cannot be a 15-cycle on all pairings. This is a separation of two obstructions, not a construction at higher orders.

## Archive checks

- [Protected Hadwiger–Nelson ports](https://github.com/eliottcassidy2000/math/blob/78f5e2de79feaee790b916ab40a7ac6dfc944337/05-knowledge/results/ports_regular_actions_hn_20261025/AUDIT.md): moving endpoint ports is a different problem from changing a local graph. Here the set of changed seams has a precise complementary-cut restriction.
- [The ternary return test](https://github.com/eliottcassidy2000/math/blob/78f5e2de79feaee790b916ab40a7ac6dfc944337/05-knowledge/results/chanpak_ternary_return_and_square_sum_nine_block_20261209.md): a scalar path count does not determine a returning attachment. Here the same 15 states admit both the physical return and the repaired cyclic return.
- [Mellin recovery of the moving-center residual](https://github.com/eliottcassidy2000/math/blob/78f5e2de79feaee790b916ab40a7ac6dfc944337/05-knowledge/results/ramanujan_grh_moving_center_log_residual_mellin_inverse_20261211.md): an aggregate read retains less than its full response family. The comparable separation here is that a single pentagon needs one change but enforcing a whole cycle family forces four. No analytic prime estimate is inferred.
