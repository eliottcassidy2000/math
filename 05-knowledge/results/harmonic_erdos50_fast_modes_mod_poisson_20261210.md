# The fast Dickman record modes have Poisson fluctuations

December 10, 2026. [The exact backward run law](harmonic_erdos50_backward_window_geometric_modes_20261210.md) is a sum of independent geometrics. [The near-critical pole calculation](erdos50_dickman_transfer_escape_rate_and_gap_20261210.md) shows one of them is exponentially slower than the rest. Remove that single slow geometric. The remaining random variable C_a has asymptotic mean log a, variance log a + π²/6 + o(1), and Gaussian fluctuations of size sqrt(log a). Its pgf also has an explicit mod-Poisson factor on real arguments 0<z<1:
    E z^C_a / a^(z−1) → Γ(2−z) exp(γ(1−z)).
Here the prime-odds tilt is 1 and a→∞. The fast modes are smaller, but do not disappear unscaled.

## Mod-Poisson factor

Let R_a be the first pole and λ₁=1/R_a. The exact run pgf, after removing the first geometric factor, is
    E z^C_a = (1−λ₁ z)/(1−λ₁) · ρ(a)/D_a(z).
Use R_a−1~e^(−γ) aρ(a) and [the fractional-fugacity asymptotic](dickman_continuous_packing_fugacity_fractional_tail_20261210.md),
    D_a(z)~ e^(γz) a^(−z)/Γ(1−z).
For fixed 0<z<1 this gives the displayed limit. This argument only asserts the real-argument convergence, not a complex-uniform mod-Poisson theorem.

## Two moments of the fast spectrum and the Gaussian limit

Write C_j=(ρ*k^{*j})(a), with k(x)=1_(x≥1)/x and C_0=ρ(a). The activity Taylor expansion is D_a(1+t)=sum_j (−t)^j C_j/j!. Factor D_a(1+t)=(r−t)J_a(t), where r=R_a−1 is superpolynomially small. Since J_a(t)=−∫_0^1 D_a'(1+r+u(t−r))du, its first three evaluations at 0 are
    J_a(0) = C_1 + O(r log²a),
    J_a'(0) = −C_2/2 + O(r log³a),
    J_a''(0) = C_3/3 + O(r log⁴a).
The remainders follow from C_j≤(log a)^j and |t|≤r in the differentiated Taylor series.

Let m_j=λ_j/(1−λ_j) for the remaining roots (j≥2). The polynomial J_a(t)/J_a(0) is precisely the product of (1−m_j t) over those roots. Its log derivatives give
    sum m_j = C_2/(2C_1)+o(1),
    sum m_j² = (C_2/(2C_1))²−C_3/(3C_1)+o(1).
To evaluate the two ratios, the convolution identities are
    k^{*2}(x) = 2 log(x−1)/x,
    k^{*3}(x) = (3/x) ∫_1^(x−2) log(x−1−u) du/u
              = (3/x)[log²x−ζ(2)+O(log x/x)].
The factor 3 in the second formula follows by multiplying by x and cancelling each of three exchangeable denominators in turn. For the last expansion put A=x−1 and write the integral as log A log(A−1) plus ∫_(1/A)^(1−1/A) log(1−v)dv/v; the latter is −ζ(2)+O(log x/x).

Convolving with ρ and using its finite moments and superpolynomial tails gives
    C_2/(2C_1) = log a+O(log a/a),
    C_3/(3C_1) = log²a−ζ(2)+O(log²a/a).
For instance on y≤a/2 expand (a−y)^(-1) and the logs at a with error bounded by a constant times y/a relative to the appropriate log scale, and on y>a/2 use the thin tail. Account for the common integral ∫ρ=e^γ in C_1~e^γ/a. It follows that sum m_j=log a+o(1) and sum m_j²→ζ(2). A geometric with mean m has variance m+m², proving the variance formula. The largest remaining mean is bounded by the square sum, so its third centered absolute moment is at most O(m) uniformly over these geometries (use their third raw moments and m bounded). The Lyapunov ratio for the sum is therefore O(log a/(log a)^(3/2)), giving
    (C_a−log a)/sqrt(log a) ⇒ N(0,1).
The slow geometric is independent of C_a in the exact spectral representation; normalized by its own mean it tends to Exp(1). Thus the two scales and their limiting laws separate without assuming independent temporal visits.
