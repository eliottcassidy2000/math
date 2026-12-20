# Every accumulation layer of the reciprocal staircase spectrum

Let S_r be the set of *unsquared* magnitudes of det[1 | 1/(a−j)], with r distinct even active sites and r−1 distinct odd inactive sites, for r≥2. The derived set S' means limits of sequences of distinct real values in S; S^(k) iterates this operation. This extends the [five-site classification above 2](https://github.com/eliottcassidy2000/math/blob/9df946775c6c2dfe661d35379d9f828beb5b4395/research/hadamard-staircase-quintic-complete-first-accumulation-family.md) to every level of accumulation at every fixed order.

For 1≤k≤r−1, the **positive** values of S_r^(k) are exactly the products of local determinant magnitudes on **at least k+1** nonempty blocks that use all the original sites in total:
* Exactly one block has one more active than inactive site. Its magnitude is the augmented reciprocal determinant with a ones column; for a singleton active site it is 1.
* Every other block is balanced and uses its ordinary square reciprocal determinant.

Site labels within each block are distinct and keep the prescribed lattice parities; there is no shared scale or position between blocks at this limiting stage. In particular,
```
S_r^(r−1) = {0} ∪ {1/q : q positive odd},
S_r^(r)   = {0},
S_r^(r+1) = ∅.
```
All intermediate derived sets contain zero. The same statements for the squared first-order coefficient follow by squaring and multiplying by the fixed factor C^(r−1).

## Why these limits are both necessary and genuine

**Necessity.** For the first derivative, translate each full layout by an even integer so its leftmost site is 0 or 1. Extract a subsequence on which the site-type word is fixed and each consecutive integer gap is either fixed or tends to infinity. A sequence of distinct determinant values cannot have every gap fixed. The fixed gaps give finite internal layouts; the diverging gaps split them into at least two groups. The [one excess-active block rule](https://github.com/eliottcassidy2000/abstract-structures/blob/1c13eaeea0d23558ab35edf4314560a7763b5bf4/abstract-concepts/staircase-separated-reciprocal-minor-factorization.md) gives the factors at a positive limit. For a balanced determinant the same argument allows only balanced groups, since a rectangular block that is not square precludes a full determinant when cross terms vanish.

Proceed likewise in subsequent layers: pick a representation with k+1 blocks for each value in the sequence, and pass to a subsequence with the same block sizes and site types. Every local determinant is bounded independently of positions (all matrix entries have magnitude at most one), so at positive limit no local factor can tend to zero. At least one block must split: otherwise stabilized layouts in every factor would stabilize the product. The result is a product on at least k+2 blocks. If there are more blocks, it is convenient to use the **at least** convention temporarily: the necessity argument proves that any limit belongs to the set of products on at least k+2 blocks.

**Sufficiency and the exact block count.** An unchanging limit along a particular embedding is not by itself a derived point. To rule out that error, take two admissible local blocks and join them by translating the right one a distance L along the even lattice. The union uses the ordinary or augmented determinant according to its combined charge. Its magnitude tends to the product of the two original magnitudes. By the Cauchy product, up to an overall sign for large L the ratio of the union determinant to the product is a rational function whose cross factors are L+y−x for each left site x and right site y, each in the numerator for equal types or denominator for opposite types. The largest difference y−x uses the unique largest y and unique smallest x and has exponent ±1, so it cannot cancel. The rational function is nonconstant. It takes infinitely many distinct values along large even L, since any particular level of a nonconstant rational function has finitely many solutions.

For products on exactly k+1 blocks, iterating this one-merge construction proves membership in S_r^(k): a fixed product on k+1 blocks is a limit of distinct products on k blocks, and the induction begins at the actual layouts. To handle “at least” in the necessity argument, products on more than k+1 blocks already lie in a higher derived set by the same construction. Derived sets are closed after the first operation, so those higher sets are subsets of S_r^(k). This proves the converse for the at-least convention as stated. At the last positive stage at most r blocks are possible because each balanced block needs an active site and the excess block needs at least one. There are therefore exactly r blocks, consisting of a singleton active and r−1 unlike pairs. An unlike-pair magnitude is one over an odd distance, so the resulting products exhaust the odd reciprocals. Their only limit is 0; at each earlier stage the positive odd reciprocals already force zero into the next derived set, and at the first stage direct odd dilation of a whole layout gives distinct values tending to zero.

## Five sites and an exact checkpoint

For r=3 let O be the positive odd reciprocals, T the magnitudes of one active-active-inactive augmented triple, and B the magnitudes of ordinary balanced two-by-two reciprocal blocks. Here
```
S_3'  = {0} ∪ (T·O) ∪ B ∪ O,
S_3'' = {0} ∪ O,
S_3'''= {0}.
```
For example, 2 is a derived point formed by the consecutive A-I-A triple paired with A-I at a diverging separation. The first nontrivial magnitude above it is not isolated from 2 by a fixed gap, as Hadamard's exact family shows. At the next level the largest value is 1, and the decreasing strata are precisely the odd reciprocals.

The [multiscale charge-tree rule](https://github.com/eliottcassidy2000/math/blob/8cf6cf9db02dfb7a6caeecd20790ae0c376729db/research/cauchy-staircase-multiscale-charge-tree.md) prices the rate of a given split; the derived-set theorem classifies which limits can occur, even as internal layouts move too. The [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) emphasizes retaining a named auxiliary column: here the ones column can live in only one block. The [conditional far-location law](https://github.com/eliottcassidy2000/math/blob/d85f365e9a6356712d3b6a72bbaed0f5e3d424f4/research/weil-staircase-reciprocal-cofactor-multifar-tail.md) sums squared minors under fixed active sites, whereas the present spectrum ranges over the active sites and concerns individual values. Neither controls the adaptive tree optimum or actual prime adjacency.
