# Large MRB peaks have independent Gaussian fluctuations but a nonzero residual coupling

2026-12-11. In the corrected Haar tangent only, [Hadamard's exact two-peak duration decoder](hadamard_mrb_double_peak_spectral_decoder_20261211.md) gives a closed large-height expansion. If the signed maxima are fixed at a,b and both tend to infinity, the peak durations fluctuate independently to first order:

    ((T_+-4a)/(4 sqrt(a)), (T_--4b)/(4 sqrt(b)), Z)
        -> (N_+, N_-, Gamma(3, rate 1)),

with all three limiting coordinates independent. Despite the independent Gaussian fluctuations, the *unscaled* cross covariance tends to 12. The correlation is asymptotic to 3/(4 sqrt(ab)). These statements hold without a bound on the ratio a/b.

The exact residual transform says more. Put k_s=sqrt(1/4+2s) on its branch near zero. For s,t,v in a fixed sufficiently small complex polydisc around zero,

    exp[2a(k_s-1/2)+2b(k_t-1/2)]
       E[exp(-sT_+-tT_--vZ) | a,b]
       = (1+8s)(1+8t)/(k_s+k_t+v)^3
         + O(exp(-c min(a,b))).

In particular the surviving joint term is not a product in s and t, although the product removed on the left is the first-passage transform for two independent drift-one-half clocks to 2a and 2b. The correction is a transform factor, not claimed to be a positive-law independent additive remainder.

## Proof

Use the exact conditional formula with D_h(s)=k_s coth(hk_s), B_h(s)=k_s² csch²(hk_s) and r=D_a(0)+D_b(0). In this formula the denominator simplifies exactly to D_a(s)+D_b(t)+v. The normalized peak factor is

    exp[2h(k_s-1/2)] B_h(s)/B_h(0)
       = (1+8s) [(1-exp(-h))/(1-exp(-2h k_s))]^2.

Choose a polydisc in which Re k_s, Re k_t are bounded below by a positive constant and the combined denominator is bounded away from zero. The displayed quotient tends to one geometrically and D_h(s)=k_s+O(exp(-c h)); r=1+O(exp(-min(a,b))). This proves locally uniform exponential convergence, and Cauchy estimates give the same convergence for any fixed number of derivatives on a smaller polydisc.

The expansion k_s=1/2+2s−4s²+O(s³) gives the centered Gaussian transforms at s=O(a^(-1/2)) and t=O(b^(-1/2)); the remaining factor tends to (1+v)^(-3), proving the joint limit. The first two marginal cumulants are

    E T_+ = 4a−2 + O(exp(-c min(a,b))),
    Var(T_+) = 16a−28 + O(exp(-c min(a,b))),

with the same formulas interchanging a and b. Indeed the log residual is log(1+8s)+log(1+8t)−3 log(k_s+k_t+v). Its first s derivative at zero is 8−6=2 and the second is -64+36=-28. Its mixed st derivative is 3*2*2=12. This proves the covariance and the claimed correlation.
