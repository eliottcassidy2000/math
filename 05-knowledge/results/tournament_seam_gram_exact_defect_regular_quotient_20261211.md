# Exact labeled Gram defect for arbitrary tournament seam changes

The [regular-child construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797031836298639) preserves the full labeled Gram when the outer seam is reversed. That condition is also necessary, and its quantitative defect splits exactly into a within-child score term and a weighted quotient term. The formula applies to **any partial change of a substitution skeleton**, not only to the directed triangle.

Let the nonempty children have sizes n_i and signed skew adjacency D_i (an arrow has entry +1 in its outgoing row and −1 in the opposite row). Put r_i=D_i 1, the vector of twice centered outdegrees in child i. Let the two oriented skeletons be s_ij and s'_ij, with F the set of unordered skeleton edges that flip. On the space of block-constant vectors with orthonormal basis 1_i/sqrt(n_i), write the weighted skew matrices

    Q_ij = sqrt(n_i n_j) s_ij,       Q'_ij = sqrt(n_i n_j) s'_ij.

If G and G' are the full labeled Gram matrices of the two signed adjacencies, then

    ||G−G'||_F² =
      ||Q²−Q'²||_F²
      + 8 Σ_i [Σ_(j:{i,j} in F) n_j] ||r_i||_2².

In particular equality holds precisely when the weighted quotient Grams agree and **every child incident to a flipped skeleton edge is regular**. Untouched children need not be regular. For full reversal the quotient term is zero, and every child must be regular whenever there are at least two children. Equality then preserves all even matrix powers as well. These statements concern labeled signed matrices and are distinct from equality of unlabeled motif counts or path-cover totals.

## Proof: orthogonal subspaces separate both defects

Write the two signed adjacencies S=D+C, S'=D+C', where D is block diagonal and C,C' have constant off-diagonal blocks. By skew symmetry G=−S² and G'=−S'². Let E be the block-constant subspace and W its orthogonal complement. Both seam matrices annihilate W and preserve E; hence C²−C'² has only an E-to-E block, with matrix Q²−Q'².

The other difference is D(C−C')+(C−C')D. The E-to-E block of D is zero since 1_i^T D_i 1_i=0. Thus this difference has only E-to-W and W-to-E blocks and is Frobenius-orthogonal to the quotient term. Its (i,j) block in the original coordinates is

    (s_ij−s'_ij) [r_i 1_j^T − 1_i r_j^T].

The two rank-one tensors are orthogonal because each r_i has zero coordinate sum. Therefore this block contributes 4(n_j ||r_i||²+n_i ||r_j||²) on a flipped pair, and zero otherwise. Counting both ordered block positions yields the 8-factor and proves the identity. Finally if the Grams are equal then S²=S'², and all even powers agree by taking powers of that common matrix.

For a full reversal with regular children, there is a particularly simple view of what remains: S acts as the same internal map on W, and as Q versus −Q on E. A marked skew probe on the quotient can still detect the seam; every even labeled power is blind to it.
