# Full saddle prefactor and exponential overshoot for actual Kummer failures

Use the hypotheses and exact model saddle from [the bounded-frequency transfer](https://github.com/eliottcassidy2000/math/commit/43693694aa14c713d9d2e7c156caf5d41fdeea25). Thus K'(t)=u=S_α(z), t=2z^α(1+o(1/log z)), and σ²=K''(t)~z^(1−2α)/(2α). Over actual primes p in [X,2X] with p≡5 mod 8, uniformly along sequences as above and for every fixed a≥0,

    Pr(B≥u+a/t) ~ exp(K(t)−tu) e^(−a)/(t σ sqrt(2π)).

In particular t(B−u), conditionally on B≥u, tends to a mean-one exponential. This concerns the much smaller microscopic scale 1/t, not the earlier large-deviation scale. The statement includes the exact model saddle in its prefactor and exponent.

## A local limit without needing all Fourier frequencies

Write V=tσ~sqrt(2z/α) and W=t(B−u). Under the independent tilt, the centered marks are independent with coefficients b_q=t w_q and Bernoulli parameters π_q. In the interface |y_q|≤1, where y_q=(q−z)log(z)/z, these parameters are bounded away from zero and one. The interface derivative approximation from the hard-conditioned proof also gives sum_q |b_q|³ π_q(1−π_q)=O(z log z): on [z/A,Az] it follows from the same exponential envelope in y and O(z/log²z) primes per unit slab; outer bands admit the same power savings after weighting by a third power. Thus the model characteristic at frequency ξ/V tends to exp(−ξ²/2) for each fixed ξ by the Lyapunov CLT or its characteristic-function expansion.

For Fourier domination use the Bernoulli product bound

    |φ_model(ξ)| ≤ exp(−c sum_(|y_q|≤1) sin²(ξ b_q/2)).

When |ξ|≤c₀/log z with c₀ small, b_q~2 log z across the interface, giving exp(−c z ξ²). In the rest of any fixed range c₀/log z≤|ξ|≤T, the sum in the exponent is at least c_T z/log⁴z. To see this uniformly, use the actual differentiable weight b(x)=t log(x)/x^α in the interface. As y varies in [−1,1], b'(y) stays bounded above and below in absolute value. The integral of sin²(ξ b(y)/2) over this band is therefore at least c_T min(ξ²,1), regardless of its phase at the midpoint: among intervals of given length, the integral is smallest when centered at a zero. The PNT classical error, via partial summation on this band, replaces the prime sum by its density-weighted integral with error o((z/log²z)/log²z), uniformly for |ξ|≤T. The bounded derivative of the integrand in y suffices. This proves the advertised damping, even at frequencies where the common leading step 2 log z would falsely predict a lattice peak.

For every Schwartz test f with compact Fourier support, insert the bounded-frequency arithmetic comparison into Fourier inversion, integrate the model bound outside the Gaussian window, and use Gaussian scaling inside. The result is

    V E_t^arith f(W) → (1/sqrt(2π)) integral_R f(v) dv.

It extends to all compact continuous tests. Indeed a nonnegative sinc-squared test with compact Fourier transform bounds the indicator of any translated unit interval, up to an absolute constant; the absolute characteristic integral estimate gives sup_b V Pr_t^arith(W in [b,b+1])=O(1), also uniform in b. Convolving a compact continuous function with a nonnegative Schwartz approximate identity of compact Fourier support allows approximation in the sum of its sup errors on unit intervals. That sum tends to zero by uniform continuity on bounded intervals and rapid decay on the remaining intervals. Thus the compact-test limit is vague Lebesgue convergence, with the stated uniform local mass bound.

## Untilting at the true overshoot scale

Apply the local limit to e^(−v) 1_(v≥a): its finite-endpoint jump is allowed by vague convergence with an atomless limit, and the positive tail is controlled by the uniform local mass bound and a geometric sum. Therefore

    V E_t^arith[e^(−W) 1_(W≥a)] → e^(−a)/sqrt(2π).

The exact likelihood ratio contributes E exp(tB)·exp(−tu), with the arithmetic moment relative to exp(K(t)) equal to 1+o(1). This proves the full prefactor; dividing the formula at a by that at zero proves the overshoot limit.
