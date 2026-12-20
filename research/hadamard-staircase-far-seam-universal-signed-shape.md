# The far reciprocal seams have a universal signed shape

[Cauchy's far-seam exponent](https://github.com/eliottcassidy2000/math/blob/6c2204679e83be07278488c101edd97d6e650d11/research/cauchy-staircase-reciprocal-far-seam-repulsion.md) determines how often k inactive sites escape radius R. Their locations, conditional on escape, have a limit *independent of the fixed active sites*. For a fixed active set with more than k elements, condition on at least k escapes and take the signed inverse locations u_i=R/j_i, randomly ordered. The limiting density on [-1,1]^k is proportional to

    ∏_i u_i² × ∏_(i<j) (u_i−u_j)².

There are exactly k escapes with conditional probability tending to one. For two escaping sites, they are on the same side with probability tending to **1/32**, rather than 1/2. Their physical distance need not be tiny: it is the signed inverse positions whose pair differences determine the density.

Proof. For a bounded continuous test function of the k-tuple, multiply the squared-wedge expansion in Cauchy's proof by the test function. Its uniform absolutely summable remainder is still O(R^(−k(k+2)−1)). The leading determinant separates into the active Gram determinant and the descending powers of j_i. Put x_i=j_i/R. After normalizing, the Riemann sum becomes a density proportional to the square of det(x_j^(−i−1)) on |x_i|>1. Passing to u_i=1/x_i gives a Vandermonde times ∏ u_i²: the column factors contribute u_i⁴ and the Jacobian contributes u_i⁻². One can first restrict all |x_i|≤M, then let M→∞ using the integrable envelope ∏ |x_i|⁻⁴. The fixed active factor cancels. The contribution of more than k escaping sites is negligible by the k+1 tail (or impossible at rank k). Discontinuities such as the sign boundary have limiting mass zero.

For two sites the full unnormalized mass is 8/15, while same-side mass is 2[2/(5·3)−2/4²]=1/60. More generally, for k≥1 the probability that all escapes are on the same side is 2 det(H_+)/det(H), with H_+_(i,j)=1/[2(i+j+1)] and H_(i,j)=1/(i+j+1) when i+j is even, zero otherwise, i,j=1,…,k. This follows by integrating the squared determinant on [0,1] or [-1,1]. 

The same expansion identifies the individual eigenvalues of the far restriction. Let d=r−1 and σ_1≥…≥σ_d>0 be the eigenvalues of the projected far Gram operator. Write M_0=1 and M_k=C^k det G_k det H_k from the tail proof. Then σ_k ~ (M_k/M_(k−1)) R^(−(2k+1)). Indeed the kth elementary symmetric function E_k is asymptotic to M_k R^(−k(k+2)). For fixed d, the product of the largest k eigenvalues lies between E_k/binom(d,k) and E_k, giving σ_k of order R^(−(2k+1)). These orders strictly separate, so the leading product is asymptotic to E_k and the constant follows by division. The invisible common term and then each failed independent direction pay distinct powers.

This is an all-order shape and spectral law for the local staircase experiment, not a result about prime adjacency.
