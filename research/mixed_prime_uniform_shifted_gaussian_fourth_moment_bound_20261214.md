# Fourth-moment error for every center of a Rademacher absolute-value read

**Proved.** For X=Σ a_i ε_i with independent fair signs, σ²=Σa_i²>0, and Z∼N(0,σ²),
     
    sup_c |E|X−c| − E|Z−c|| ≤ C (Σ a_i⁴)/σ³.

This strengthens the [uniform O(max a_i) Fourier bound](https://github.com/eliottcassidy2000/math/blob/6f82f0ca637353702d1a2dbc865dff0a0ab17889/research/mixed_prime_global_gaussian_remainder_largest_sheet_fourier_20261214.md), and extends the [centered Stein check](https://github.com/eliottcassidy2000/math/blob/8ad43dd2d3f195a5f153c50703432f9d88d7b2ad/research/mixed_prime_first_primes_stein_remainder_and_explicit_third_upper_20261214.md) uniformly in the cusp location, keeping the fourth-moment sum rather than its bound by the largest sheet. Equal weights at c=0 already show that this order cannot be improved uniformly over such sums.

## Shifted Stein solution: one derivative grows, but only linearly

Normalize σ=1. Let G be standard normal, μ_c=E|G−c|, and let f_c solve f'−x f=|x−c|−μ_c with the standard Gaussian integrating factor. Symmetry gives f_c(x)=−f_{−c}(−x), so study x≥0. Write

    R(x) = ∫₀∞ exp(−xt−t²/2) dt,
    L(x) = exp(x²/2) ∫_{−∞}^x exp(−t²/2) dt.

For x≥c the right-hand tail integral gives f_c(x)=−1+(c+μ_c)R(x); use ∫₀∞(x+t) exp(−xt−t²/2)dt=1. Here 0≤c+μ_c≤2x+E|G|, using c≤x and μ_c≤|c|+E|G|. Both |R''(x)| and |R'''(x)| are bounded by C/(1+x)^3 and C/(1+x)^4, respectively, by differentiating the integral.

For 0≤x<c, write |x−c|=c−x+2(x−c)_+, and put m_c=E(G−c)_+. Now the left integral gives f_c(x)=1−2m_c L(x). The inequality m_c≤m_x≤C exp(−x²/2)/(1+x)^2 follows by integrating t exp(−xt−t²/2) on [0,∞). Also L'=1+xL,
     
    L''=(1+x²)L+x,        L'''=(x³+3x)L+x²+2,
     
and L≤√(2π)exp(x²/2). Thus |f_c''|≤C and |f_c'''(x)|≤C(1+|x|) off the cusp, uniformly in c. The solution and first derivative are continuous at c, the latter by the Stein equation with continuous right-hand side. In particular f_c' is uniformly Lipschitz. The linear-growth bound, not a uniform bound on the third derivative, is what the shifted cusp needs.

## Symmetric replacement and the small interval around the cusp

Use nonnegative normalized weights b_i=|a_i|/σ, B=max b_i, T=Σb_i³. Choose coordinate i with probability b_i² and replace its signed weight by U_i uniform on [−b_i,b_i]. The resulting X* satisfies E[Xf(X)]=Ef'(X*) in the normalized variables, by conditioning on all signs except i and integrating the derivative across that interval.

If B>1/2, the Lipschitz bound gives an absolute constant for the difference of the normalized expectations, and Σb_i⁴≥1/16 absorbs it. Otherwise write Y_i for the omitted sum. Conditional on Y_i=y with |y−c|>b_i, both perturbations stay on the same side of the cusp. Taylor expansion of f_c' at y has a linear term whose mean is zero for both perturbations. The third-derivative bound yields conditional error ≤C b_i²(1+|y|). Since E|Y_i|≤1, this part contributes O(b_i²) before weighting by b_i².

In the interval |Y_i−c|≤b_i use only Lipschitz continuity; the conditional error is O(b_i). The [independent-summand Berry–Esseen bound](https://jugander.github.io/rare/Esseen1942_OnTheLiapounoffLimitOfError.pdf) gives P(|Y_i−c|≤b_i)≤C(b_i+T), since Var(Y_i)=1−b_i²≥3/4. The bound is uniform in c and includes endpoint atoms by using the left limit of the distribution function at the lower endpoint. Summing both contributions with weights b_i² gives

    C(Σ b_i⁴ + T²) ≤ 2C Σ b_i⁴,

by Cauchy–Schwarz and Σb_i²=1. Undoing the normalization proves the theorem. At even n with identical weights a, the centered absolute moment is n a·2^(−n) binom(n,n/2), and its normal error has order a/√n, exactly the fourth-moment bound's scale.

## What this changes in star comparisons

Set a_i=p_i/2, or use the modified shift weights divided by two. The Gaussian comparison is now uniform over **all** center offsets at error O(Σp_i⁴/Q^(3/2)), with Q=Σp_i². The shift may be selected by the median or by a forced denominator bit without invalidating the comparison. This does not remove the error from discarding small-sheet variance in a global lower bound, nor the price of modifying the bank or subtracting the selected maximum. Those are structural losses, not normal-approximation losses.
