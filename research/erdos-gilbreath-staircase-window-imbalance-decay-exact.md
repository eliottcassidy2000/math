# Window imbalance fixes the exact decay of a separated staircase minor

The [separated-window survival rule](https://github.com/eliottcassidy2000/abstract-structures/blob/1c13eaeea0d23558ab35edf4314560a7763b5bf4/abstract-concepts/staircase-separated-reciprocal-minor-factorization.md) and the [sharp split quintic](https://github.com/eliottcassidy2000/math/blob/21dfb4a758ae8642ce8dc028b36e502c060aee59/research/erdos-gilbreath-staircase-split-balanced-quintic-gate.md) concern the limit when cross-window entries vanish. There is a precise rate for every minor that vanishes.

In window i translate fixed local active and inactive sites by an even integer R u_i+O(1), with distinct real u_i. Write δ_i=a_i−b_i, the difference between the numbers of active and inactive sites in window i, and suppose Σδ_i=1. For the coefficient with r active and r−1 inactive names, its magnitude is asymptotic to

    C^(r−1) (∏_i Q_i) (∏_(i<j) |u_i−u_j|^(2δ_iδ_j))
        · R^(−(Σ_i δ_i²−1)),

where Q_i is the squared product of same-sheet differences divided by the squared product of cross-sheet differences, all **within** that window (empty products are one), and C=4/π². The prefactor is strictly positive. This describes the reciprocal limiting kernel, not a uniform error claim about its use in a finite tableau.

**Proof.** Use the [augmented Cauchy determinant product](https://github.com/eliottcassidy2000/math/blob/3bfaf35b2a7e5a01f1e44e789e2d19c764a9784f/research/cauchy-staircase-five-read-mixed-opening-reciprocal-area.md), square it, and group all differences by their pair of windows. Across windows i,j the exponent of the common scale R|u_i−u_j| is 2(a_i a_j+b_i b_j−a_i b_j−b_i a_j)=2δ_iδ_j. Sum and use Σδ_i=1. Inside each window the differences have not moved. The same argument gives relative error O(R^−1) when the rounding shifts are bounded.

The exponent vanishes only for one +1 and all other imbalances zero, recovering the block criterion. In two windows, δ=(s+1,−s) gives **R^(−2s(s+1))**: a deficit of one costs R^−4 and a deficit of two costs R^−12. By contrast, with the same s inactive names dispersed into s distinct far windows and all active sites in one window, the exponent is **s(s+3)**; for s=2 this is R^−10 instead of R^−12. This explains the exponents on the generic separated-point region of the [joint far-seam tail](https://github.com/eliottcassidy2000/math/blob/6c2204679e83be07278488c101edd97d6e650d11/research/cauchy-staircase-reciprocal-far-seam-repulsion.md): summing s point locations at scale R adds s powers of R, yielding s(s+2). It does not replace that tail proof, which also controls near coincidences and uneven scales.

The result is for a coefficient in the staircase derivative, not an adaptive optimum or a result about actual prime gaps.
