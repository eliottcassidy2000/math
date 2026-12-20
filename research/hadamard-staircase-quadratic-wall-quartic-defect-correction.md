# At the quadratic strong-wall scale the defect law has a quartic correction

In the radius-first signed location model, start from the [shifted-scale Laguerre formula](https://github.com/eliottcassidy2000/math/blob/a01dad5e2f598a23f31697aa9abb93456a16c414/research/hadamard-staircase-strong-wall-defects-quadratic-scale.md). If β/m²→c∈(0,∞), and d/m→δ∈[0,1], then

    P(X=m±d)/P(X=m)
      ~ [A_(m+d) A_(m−d)/A_m²] [4(β+m−1)]^(−2d²)
        × exp[(δ²/2−δ⁴/3)/c²],

where A_j=∏_(l<j)(l!)². The correction to the shifted-scale prediction survives only for a defect of the order of m. Fixed d retains the uncorrected asymptotic.

Proof. In the exact expression of the prior note write s=m+d, t=m−d, κ=2β−1, λ=1+(2m−1)/κ. The two independent Laguerre ensembles have rates λ→1. On the event max y_i≤C m with C large fixed, Taylor expansion gives their residual log factor

    V = (1/(12κ²)) Σ_same(i<j)(y_i−y_j)²
      + (1/(4κ²)) Σ_cross(i,j)(y_i−y_j)² + o(1).

Indeed twice log(sinh(u)/u)=u²/3+O(u⁴), twice log cosh(u)=u²+O(u⁴), and the total remainder is O(m⁶/κ⁴). On this event V is bounded uniformly. The complementary contribution to E_λ exp(V) is exponentially small by the same untilting and Gaussian net argument: the untilting factor is exp(O(m)) and C can make the rate-one tail exp(−Am) with any fixed A.

For a rate-one square Laguerre matrix of size l=O(m), its sums T₁=Σy and T₂=Σy² satisfy T₁=l²+o_P(m²) and T₂=2l³+o_P(m³). Write the matrix as GG*, where G has iid standard complex Gaussian entries. The first sum is a sum of l² independent exponentials. The second mean is 2l³ by the two Gaussian Wick pairings. Its variance is O(l⁴) by the Gaussian Poincaré inequality applied to tr(GG*)²: the squared gradient is a fixed constant times tr(GG*)³, whose expectation is O(l⁴) from the same Gaussian norm tail (or the six Wick pairings). Rescaling each eigenvalue by λ⁻¹ does not change these limits. Empty sectors are included.

The same-side pair sum for size l is lT₂−T₁², so each contributes l⁴+o_P(m⁴). The cross sum is tT₂(S)+sT₂(T)−2T₁(S)T₁(T)=2st(s²+t²−st)+o_P(m⁴). With s/m→1+δ, t/m→1−δ and κ/m²→2c this gives V→(1/6+δ²/2−δ⁴/3)/c² in probability. Truncation and boundedness give convergence of the exponential expectation; dividing by the balanced sector cancels the term 1/(6c²). This computes the side-count ratio in the radius-first model. It makes no claim about prime gaps or about the proportional regime β∼cm.
