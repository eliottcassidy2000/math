# At a closed gap the first spectral curvature is a positive pair sum

For period p≥2 and positive masses m_j, write A_j(λ)=[[2−λm_j,−1],[1,0]], M=A_p⋯A_1, and let P_j=A_j⋯A_1, P_0=I. Suppose at λ_0 the gap is closed in the sense M(λ_0)=εI, ε∈{+1,−1}. Form the row r_j=(1,0)P_(j−1)(λ_0). Then the normalized trace has the exact expansion

    ε tr M(λ_0+δ) = 2 − C δ² + O(δ³),
    C = Σ_(i<j) m_i m_j det([r_i;r_j])² > 0.

This quantifies the reopening into the band on both sides, not just the vanishing of the first derivative. Even fixing the dark wave, its multiplier, and the closed-gap shear does not determine C.

**Proof.** Use J=[[0,−1],[1,0]]. One checks A_j^(-1) A'_j = m_j J e_1 e_1^T. Differentiating the product, and using P^(-1)J=JP^T for determinant-one P, gives M^(-1)M'=JQ with Q=Σ_j m_j r_j^T r_j. At λ_0 write εM(λ_0+δ)=I+δB+δ²D+O(δ³). Its determinant is identically one, giving tr B=0 and tr D=−det B. Since B=JQ and det J=1, this coefficient is −det Q. Expanding the two-by-two determinant gives the displayed pair sum. The first two rows r_1=(1,0), r_2=(2−λ_0m_1,−1) are independent, so C is strictly positive.

**Example, extending the [zero-mass shear calculation](./weil-periodic-dark-pole-zero-mass-shear-and-gap-closure.md).** At λ_0=1 take masses (2,a,2,4−a) with 0<a<4. All have the same Dirichlet wave with zeros at the even sites, the same multiplier +1, and M(1)=I. Put A=2−2λ, B=2−aλ, D=2−(4−a)λ. The period trace is exactly

    2 + A²(BD−4).

Thus C=16+4(a−2)², with range [16,32). Moving mass between the two zeros can change curvature by almost a factor of two while preserving both the wave and the closed boundary. The dependence is on the pair of named transported rows, not just the number of marks. This is a local positive-mass transfer result, not a global arithmetic realization.
