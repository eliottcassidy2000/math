# A quadratic fast-phase error for growing Dirichlet detuning

For the three heights 0,h,2h+d use the deterministic normalized support in [Kaczynski's detuning setup](https://github.com/eliottcassidy2000/math/commit/90820fdc7b876039c77ddb72acf58cab0a4ba4bb). If L=log X, d→infinity, d=o(L), d^(3/2)=o(h), and h stays below the effective prime-equidistribution ceiling described below, then the optimized normalized support is

    C(infinity) + kappa/d + o(1/d),

with the same positive kappa from the wrapped exponential saddle. This improves the fast-angle freezing condition d²=o(h), without assuming equal outer support weights before the averaging. The result concerns deterministic support, not a near-edge probability or GRH.

## Averaging lemma

Let nonnegative weights w0,w+,w- sum to one, and put

    F(theta,beta) = | w0 + exp(i beta)(w+ exp(i theta)+w- exp(-i theta)) |.

Let Fbar be its mean in theta, let Omega>=2d and d>=1. Uniformly in all weights and phases,

    integral_0^infinity e^(-s) [F(theta0-Omega*s,beta0-d*s)
                           - Fbar(beta0-d*s)] ds
         = O(1/Omega + (d/Omega)^2).

For each theta the second derivative in beta is a signed measure of uniformly bounded total variation. To see this, replace the norm by sqrt(|z|²+eps²); this is a smooth convex function with gradient of norm at most one. Its second derivative along the phasor is bounded below by -|w+ exp(i theta)+w- exp(-i theta)| >= -1. The integral of the periodic second derivative is zero, so its total variation is at most 4pi, also in the limit. Thus the slow Fourier coefficient f_m(theta) has L² norm O((1+|m|)^(-2)), using normalized Haar measure in theta.

Expand both angles and subtract the n=0 fast coefficient. Each surviving coefficient is multiplied by 1/(1+i(n Omega + m d)), up to unit phases. At fixed m, Parseval and Cauchy–Schwarz bound its contribution by

    O((1+|m|)^(-2)) * [1/Omega + 1/sqrt(1+dist(md,Omega*(Z without 0))²)].

Indeed, after the nearest allowed n, the other denominators have a reciprocal square sum O(Omega^(-2)). The calculation can first be made for Fejér polynomials (which preserve the L² bounds), then passed to the uniform limit.

For |m|<=Omega/(2d) the total cost is O(1/Omega). Partition the remaining m into the bands nearest each signed nonzero n Omega under m d. On one such band the squared coefficient decay contributes O((d/(|n| Omega))²). The sum of the reciprocal distances with the square-root cutoff is O(1+log(2+Omega/d)/d), by spacing d. Sum over n. The logarithmic part is O(1/Omega) because log(2+u)/u is bounded for u=Omega/d>=2. This proves the lemma. The quadratic resonance allowance cannot be discarded in this regularity class: for a single mode M^(-2)cos(theta-M beta), take Omega=M d and aligned phases.

## Prime support

With S=-(log(p/X))/2, the two angular speeds are Omega=2h+d and d, up to changing the initial phases. The prime normalization for this kernel is (log X)/(2 sqrt(X)) times the sum of p^(-1/2) F over p<=X. Uniformly in angles and weights, apply partial summation above sqrt(X) using the [effective prime number theorem](https://arxiv.org/abs/2204.01980). The derivative in p of p^(-1/2) F is O((1+Omega+d)p^(-3/2)) almost everywhere. Below sqrt(X) the trivial low-prime bound contributes O(L X^(-1/4)). Replacing log(Xy) by log X for y=p/X costs O(1/L), using y>=X^(-1/2) and the finite moment integral of |log y| against y^(-1/2). Thus the prime sum differs from its continuous exponential-radius integral by

    O(1/L + (1+Omega+d) exp(-c sqrt(L)) + L X^(-1/4))

for some absolute c>0 (absorbing polynomial logarithmic factors). For example, Omega<=exp((c/2)sqrt(L)) suffices. More generally require d times this error to vanish. Uniformity allows taking max over original alignments and min over the support simplex. Only *after* averaging, symmetry and convexity equate the two outer weights. Now apply the wrapped saddle expansion; the total fast-phase and prime-transfer error is o(1/d) under the claimed hypotheses.

A finite scout of the reciprocal-distance bound at 107 integer pairs 2<=Omega<=1024 agreed with the stated scale. The proof and resonance example do not use that scout.
