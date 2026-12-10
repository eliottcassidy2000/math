# Every optimal Ferrers shield must dilute its exterior strips

The [resolvent](https://github.com/eliottcassidy2000/math/commit/8569dbbcf0d992f058ce6677c096af3f3da90444b) determines the inner continuum profile p_*, and [Euler’s stability](https://app.slack.com/archives/C0CR5PHT4LR/p1796943802364639) forces its cut-norm geometry on near-optimal discrete shields. The exterior is also rigid, in a different sense: each strip has a prescribed limiting row/column budget, but its erasures **must spread over ω(H) effective exterior columns or rows**. No fixed-width KH×KH corner can attain the optimum.

Here H=(α−1)log_Q n for fixed Q and α>1. Consider any sequence of deterministic refresh sets achieving correlation at most n^(−α) with cost (C_*+o(1))H². Write a≈0.411321 for the zero-multiplier mass of the resolvent. In units of H²:

* Each exterior strip has mass tending to a²/4. The mean exterior degree on a row at normalized demand u tends in L¹ (after any increasingly fine admissible block averaging) to (u−1+a)_+/2, and the same holds for column degrees in the reflected strip.
* Erasures outside both the inner corner and its two exterior strips have total o(H²).
* If d_c counts the number of erasures in the first H rows at an exterior column c, then Σ_c d_c²=o(H³). Thus (Σ_c d_c)²/Σ_c d_c²=ω(H). The reflected strip satisfies the identical statement.
* More quantitatively, restricting even one exterior strip to at most KH columns (or rows), K≥1 fixed, forces asymptotic cost coefficient at least C_*+a⁴/(128K).

## Keep the second-order part of the pair count

Partition the early rows and late columns into m blocks of comparable size, with m→∞ and m/H→0. Write γ=2P−P² for the observed inner block densities P and G(x)=1−√(1−x). For a row block I, let p_I(c) be the fraction of rows in I erased at exterior column c. Use the normalized strip degree and collision sums

    e_r(u)=H^(−1) Σ_c p_I(c),
    J_r(u)=H^(−1) Σ_c p_I(c)²,    u in block I.

Define e_c,J_c by reflection. One has 0≤J≤e on each block. If two distinct rows are sampled uniformly in I, the fraction meeting that column in their union is exactly 2p−p²+p(1−p)/(|I|−1). Unlike the earlier linear exterior estimate, keep its negative p². In the inner corner Jensen over each column block gives the same upper bound on the leading term using the block density P. From the necessary union bound one obtains, one inequality per row block and its transpose,

    A_r(u)+2e_r(u)−J_r(u) ≥ u−err_r(u),

where A_r is the inner γ marginal. The integrated nonnegative error is O(1/m+m/H): the first term is the demand variation across a block, the second is the finite-pair correction. For exterior columns the latter correction is bounded by Σ p/(|I|−1), not by the number of exterior columns. The total erasure count is O(H²), so this integrates to O(m/H) after normalization. These estimates apply with rounding H to an integer.

## Use the multiplier on the enlarged, discrete functional

Let λ be the decreasing quantile in the resolvent, and put θ(u)=1/2−λ(u)∈[0,1/2]. The pointwise optimizer γ_* has

    G(γ) ≥ G(γ_*) + [θ(u)+θ(v)](γ−γ_*) + (1/8)(γ−γ_*)².

For a positive optimizer the linear term is its exact derivative; for optimizer zero it lies below the right derivative, which is sufficient on [0,1]. The quadratic term follows from G''≥1/4. The optimal marginal deficit is D(u)=(u−1+a)_+. Because θ=1/2 wherever D>0, the optimal outside cost is θD=D/2. Inserting the corrected block constraints on both axes now gives, for the total normalized cost C and with e_free the normalized cost outside the corner and both strips,

    C−C_* ≥ (1/8)||γ−γ_*||₂² + e_free
       + ∫[θ(J_r+J_c) + (1−2θ)(e_r+e_c)] − O(1/m+m/H).       (1)

Each term before the error is nonnegative. In particular θJ+(1−2θ)e≥(1−θ)J≥J/2 since J≤e. Thus optimality forces both collision integrals to zero without needing a positive lower bound on θ near an endpoint.

For each exterior column Jensen over row blocks gives (d_c/H)²≤∫p_I(c)²du up to harmless integer normalization. Therefore Σ d_c²/H³≤∫J_r→0, and similarly for columns. The constraints also give (D/2−e_r)_+≤(1/2)|A_r−A_*|+err_r/2. Its integral vanishes by (1); likewise for e_c. Continuity and boundedness of G give convergence of the inner cost to its optimum, so the total costs force the two nonnegative overages to vanish as well. We get the claimed L¹ result and the exterior mass ∫D/2=a²/4 on each side.

For the quantitative width bound write s=||γ−γ_*||₂. If s≥a²/4 the curvature term is ≥a⁴/128. Otherwise the row constraints give ∫e_r≥a²/8−o(1). If the strip uses at most KH exterior columns, Cauchy–Schwarz gives ∫J_r≥(∫e_r)²/K, so (1) yields the excess a⁴/(128K) in this case also. The result is a structural necessity for deterministic designs, not just a justification for using long thin strips in the construction.
