# Reliability curve for the two-error marked matrix-block model

The [block-entropy transfer](https://github.com/eliottcassidy2000/math/commit/1b7311c338371de6ee08ce3bffadd3166c68a303) treats relative Frobenius error tending to zero at any speed. Here is the exact per-copy spectral rate when that error must be **exponentially** small. This quantifies when mass-trimming stops hiding a marked block allocation; it does not equate a panel's total variation to this Frobenius error model.

Use the notation of that transfer: locally disjoint shared-index blocks with weights w_i, squared norm fractions p_i>0, half-perimeter Δ, and s_i proportional to 2^(w_i/Δ). Let η>0. Impose relative norm error at most 2^(−ηn+o(n)), in addition to the dyadic and divisible error assumptions of the [finite preprint theorem](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269ca/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L305). Then the sharp asymptotic value of P(Z_n)/n is
[
 R_\eta=\max_{D_2(f\|p)\le 2\eta}\left(\sum_i f_iw_i+\Delta H_2(f)\right)
        =\mathcal P(Y)-\Delta\min_{D_2(f\|p)\le 2\eta}D_2(f\|s).
]
At η=0 use the vanishing-error, rather than bare 2^{o(n)}, convention. This gives the previous R_0. The untrimmed rate is first forced at η_*=D_2(s||p)/2; if s=p it is forced already at zero.

## Lower and upper bounds

A type t/n=f has squared norm mass between (n+1)^{-m}·2^{-nD_2(f||p)} and 2^{-nD_2(f||p)} for m blocks, by the multinomial type inequalities. Fix any f strictly inside the divergence ball and choose convergent integral types. Dividing the global squared error bound by their mass gives relative error tending exponentially to zero in the type, since 2η>D_2(f||p). The disjoint local restriction leaves one shared-index product built from the common type label and the rectangular factors. The finite preprint theorem and monotonicity therefore give its limiting weight as a lower bound. Every boundary type is approached by mixing with p, so take the maximum over the closed ball.

Conversely, keep every type with D_2(f||p)≤2η+\gamma_n, where \(\gamma_n=(m+1)\log_2(n+1)/n\). The sum of discarded squared masses is at most 2^{-2ηn}/(n+1), by the upper type bound and at most (n+1)^m types. In particular this attains even the literal relative-error bound 2^{-ηn} with b=0 and G=0. The retained blocks are locally disjoint, have exact spectral value from direct-sum additivity, and only polynomially many types, so their per-copy value tends to the displayed maximum. The argument establishes attainability of the spectral value, not achievability by a wire network at that value. A subexponential sum of wire restrictions is still subject to the corresponding lower bound on its most expensive summand.

## Inversion of the precision curve

When 0<η<η_* and s≠p, the unique optimizing distribution is
[
 f_i(\theta)=\frac{p_i^{1-\theta}s_i^\theta}{\sum_j p_j^{1-\theta}s_j^\theta},
 \qquad D_2(f(\theta)\|p)=2\eta,\qquad 0<\theta<1.
]
This follows by minimizing D(f||s)+λD(f||p) at λ=(1−θ)/θ; its unconstrained minimizer is exactly the stated positive tilt. Divergence to p grows strictly with θ, since its derivative is θ times the variance of log(s_i/p_i) in consistent units. Thus no optimization over a growing tensor is needed, only a one-dimensional inversion.

From the quadratic expansion of divergence at p, if s≠p,
[
 R_\eta=R_0+
 2\sqrt{(\ln 2)\,\operatorname{Var}_{i\sim p}
             (w_i-\Delta\log_2p_i)}\,\sqrt\eta+O(\eta).
]
Indeed the local admissible displacement has quadratic norm Σ(δ_i²/p_i)≤4(ln 2)η to leading order; maximizing its dot product with w_i−Δ log₂p_i gives the centered variance term by Cauchy–Schwarz. A displacement in that maximizing direction, shortened by relative O(√η), provides the matching bound.

## The two 9×9 cut twins

For the marked masks with paired widths (1,4,4) and (2,2,5), all three cut ranks still coincide, but the two rates saturate at different required error exponents: η_*≈0.01618469 and 0.02941956, respectively. At η=0.01 the corresponding rates are about 8.83224 and 8.80227 bits per copy. Both examples have the same mass, so these gaps come from the block-frequency law, not the norm scale. The computation uses p_i proportional to u_iv_i and s_i proportional to (u_iv_i)^(2/3); the inner dimension stays 9.

No assertion here concerns an unmarked tournament trace or the uniform archimedean certificate needed for global arithmetic transfer.

## Recursing the block packet rescales both axes exactly

For k marked recursive copies (block widths multiply), the reliability curve of the superpacket is k·R_{η/k}(Y), and its saturation exponent is kη_*. This extends the [recent amplification for equal-cut examples](https://github.com/eliottcassidy2000/math/commit/fa07475d777377a463d5a64c05f6f7d2eaf68894) to the full precision curve. One proof is that both reference distributions become product distributions p^⊗k and s^⊗k; every optimizing tilt therefore factors and its divergence and weight add. This is a statement about the per-supercopy coefficient, not a claim that the error exponent per original copy changes.
