# Sharp noise distance for junction-tree block margins

Extend the [many-schedule junction-tree census](https://github.com/eliottcassidy2000/math/blob/e6fd6486556f7c5eabdd4702b2f2523c50f33e6c/research/bott-many-batch-partitions-junction-tree-census.md). Let r named partitions have distinct nonempty intersection atoms. Suppose there is a tree J on those atoms such that the atoms of each named block form a connected subtree. An atom i carries its r block names Sigma_i. Read each block's additive margin once, as a separate coordinate. The unknown atom values can live in any nontrivial abelian group, including integers, a finite field's additive group, or a fixed precision quotient. There is no positivity assumption in the code calculation.

For at least two atoms put
```
delta = min_(ij in E(J)) [r − |Sigma_i intersect Sigma_j|].
```
This value is independent of the junction tree: equivalently it is the smallest number of shores in which *any* two distinct atoms differ. Indeed every name shared by two atoms occurs along their whole tree path, so every path edge shares at least those names. Conversely tree edges are particular pairs.

**Exact distance of the margin reads:** min(r,2 delta). **If the total of the atom values is known exactly:** the distance within that fixed-total fiber is 2 delta. Hence the two models recover uniquely from e wrong margins and u marked erasures exactly when 2e+u is strictly below their respective distance. With positive integer sizes the same fixed-total obstruction can be realized whenever the total exceeds the number of atoms, by moving one unit between two atom sites.

## Proof: private blocks at the ends of the surviving span

Compare two atom assignments and let S be the support of their difference. A single changed atom affects precisely its r named margins. If there are at least two changed atoms, take the smallest subtree of J spanning S. Its two extreme leaves i,j are changed atoms. At i, any name belonging to i but not to its neighbor in this subtree can occur at no other changed atom: the connecting path would have to pass that neighbor. That margin therefore returns exactly the nonzero difference at i. There are at least delta such names. At j the same holds, and the two lists are disjoint since the respective margin has only one changed atom. So at least 2 delta reads change. The bound is attained by putting opposite nonzero values on the endpoints of a minimizing edge; all shared names cancel and the total is zero. Those two assignments and a singleton give the asserted exact distances. When the total is known a singleton difference is impossible. In the one-atom degenerate case the unrestricted distance is r and a supplied total already gives the answer.

The distance guarantee with errors and erasures follows by comparing two words: if at most u disputed coordinates can be erased and the remaining differences can be split into two lists of at most e, their noisy transcripts can coincide, and otherwise they cannot. This is a uniqueness theorem, not a claim of a fast general noisy-margin decoder.

## Unit pivots rather than a denominator

The junction-tree census's leaf peeling also selects an exact square integer row minor of determinant ±1. Record one private name at each leaf deletion, and one remaining name at the end. A name selected earlier has no unknown atom left after its leaf is removed, hence cannot be selected twice. In deletion order the selected rows are triangular with diagonal ones: there may be contributions from already-removed atoms, but none from still-unknown atoms other than the current leaf. Thus the noiseless reconstruction works without division and at all prime-power precisions with the same marked pivot set. Adding repeated *shores* for noise control is different: if two atoms share a shore's block, repeating that shore does not increase the number of reads separating that pair.

This gives a comparison with [the dyadic cut-distance calculation](https://github.com/eliottcassidy2000/math/blob/7adc35d77b7fd877f25a28815a63934ccee39cdc/research/gilbreath-dyadic-comparison-exact-all-noise.md) and with the [projective multiplication guard](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f2f8332d24e56e11ef5e129aa48efb7de31296ec/sources/ramanujan-projective-incidence-multiplication-guard-generalization.md): tree margins have an integral *linear* comparison and an exact noise distance. Neither gives a multiplication-tensor transport, a global shtuka, or an arithmetic prime-sign assertion.
