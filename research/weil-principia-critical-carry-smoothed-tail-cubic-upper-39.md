# Smooth the carry tail before integer rounding: cubic upper constant 39

Scope: critical unrestricted signed words in the model of the [real-tail construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md), not the phase-pinned Collatz question. The [current Euler bound 180](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md) pays 145 times the amplitude of arbitrary independent adjacent carries. A box-convolution changes that coefficient to almost 17, without altering the leading support cost. In particular,

    limsup_(r -> infinity) L_min(r)/r^3 <= 39.

## 1. Dual test on the averaged polynomial

Keep b=17^r, D=17b+65, a=64/81, lambda=log(81/64), and the existing integral ramp y_0=b through y_s=0. Its length satisfies s+1 <= 12.04r eventually, since log(17)/lambda < 12.04. The prescribed moment functional after subtracting the ramp is

    F(p) = -ab sum_(n>=1) a^(n-1) p(-n) - sum_(j=0)^s y_j p(j)

for every polynomial of degree <r. Put M=39r^3, I=[s+1,s+1+M] intersect Z, K=4096, J=[s+1,s+M+K]. Extend the free vector x on I by zero and write the prospective tail as

    y_j = (1/K) sum_(h=0)^(K-1) x_(j-h).

Its support is J intersect Z. Its moment image is sum_(i in I) x_i q(i), with q(i)=K^(-1) sum_(h=0)^(K-1) p(i+h). In particular q has degree <r and the same leading coefficient as p. Use |x_i|<=0.995b; the support function of this box's moment image is exactly 0.995b sum_I |q(i)|.

Set S=max_J |p| and Q=max_[s+1,s+1+M] |q|. For every point of J there is an x in the latter interval within K-1; every x+h is within 2K of that point. Markov's inequality on J gives max |p'| <= 2(r-1)^2 S/(M+K-1), so

    Q >= (1-4K r^2/M) S = (1-O(1/r))S.

The rescaled Legendre reproducing-kernel bound and Riemann comparison used in the previous papers apply directly to q:

    Q <= (r^2/M)(sum_I |q(i)| + 2r Q).
    sum_I |q(i)| >= 37r Q.

Extrapolation from J, by Chebyshev, bounds the ramp's contribution to |F(p)| by 12.04r b S exp(2 sqrt(12.04/39)). For the exterior measure at -n the same estimate with distance s+1+n gives O(bS), by the geometric series bound with a exp(lambda/2)<1. Thus uniformly in nonzero p,

    |F(p)|/(b sum_I |q(i)|)
      <= (12.04/37) exp(2 sqrt(12.04/39)) + O(1/r)
      < 0.995 eventually.

For example 2 sqrt(12.04/39)<1.112 and exp(1.112)<3.041, giving the leading term <0.99 (Taylor series with a geometric remainder). Finite-dimensional convex separation now supplies one vector x satisfying **all** the original moment equations. No claim that convolving an arbitrary already-correct tail preserves its marks is made: we solve against the adjoint averaged polynomial to maintain the marks exactly.

## 2. Integer phase and exact edge budget

The zero extension at both ends is essential. It gives |y_j|<=0.995b and the exact telescoping formula

    y_(j+1)-y_j = (x_(j+1)-x_(j+1-K))/K,

hence |y_(j+1)-y_j|<=2*0.995b/K. All edges in the tail and both zero joins have

    |81 y_j-64 y_(j+1)|
       <= 0.995 b (17+128/K) = 16.94609375 b.

The original ramp digits are unchanged. The [quotient rounding lemma](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md) applies on J, since the target Hasse coefficients are integer at b=17^r and the ramp is integer. Its carry perturbation is <=2^(r-1), thus its edge perturbation <=145*2^(r-1)=o(b). This fits in the strict leftover cap. The total integer length is M+s+K+1=39r^3+O(r) with fixed K. More generally every C>2 for which tau*exp(2*sqrt(tau/C))/(C-2)<1, tau=log(17)/lambda, is an admissible asymptotic constant by choosing a fixed amplitude fraction strictly between that expression and 1, then a sufficiently long fixed convolution. This does not optimize over all kernels or prove the sharp leading constant.

## 3. Three archive mechanisms and a Gilbreath control

* [Flat/sloped dyadic Zeckendorf rails](https://github.com/eliottcassidy2000/math/blob/f23708f8c290037ed28a0fed025adec862f23df8/05-knowledge/results/dyadic_zeckendorf_ternary_smoothing_20261207/README.md) separate exact contact values from derivative constraints. Here the ramp is the fixed contact, and the tail is retargeted before smoothing rather than shifting the contact.
* [LRC14 raw-carrier box spline / Poisson duality](https://github.com/eliottcassidy2000/math/blob/f23708f8c290037ed28a0fed025adec862f23df8/01-canon/theorems/THM-4392-lrc14-raw-carrier-box-spline-fourier-poisson-duality.md) distinguishes smoothing on a physical carrier from the induced transformed test. Here the adjoint average of p is the exact transformed test.
* [Prime-count plateau rigidity](https://github.com/eliottcassidy2000/math/blob/f23708f8c290037ed28a0fed025adec862f23df8/research/gilbreath-phase-rigidity-forces-prime-count-plateaux.md) uses the two end strips under a moving average. The discrete carry derivative likewise reads just two endpoints, bypassing interior total variation.

For Gilbreath, the corresponding endpoint mechanism gives a precise failure of unmarked smoothing. Define A_K f(i)=K^(-1)sum_(h=0)^(K-1) f(i+h), Df(i)=|f(i+1)-f(i)| for an arbitrary nonnegative gap row f (in particular actual half-prime-gaps). Then

    A_K Df(i) - D A_K f(i)
      = (sum_(h=0)^(K-1)|f(i+h+1)-f(i+h)| - |f(i+K)-f(i)|)/K.

This is twice the smaller of the total rising and total falling variations divided by K. It vanishes exactly on monotone windows, not simply windows with small endpoint difference. Already consecutive primes 5,7,11,13 have half-gaps (1,2,1): A_2 has equal neighboring values while A_2 D=1. Their smoothed fold hides all the true fold mass. At arbitrary depth the local loss formula applies to the actual row D^t f; transporting a coarsened row instead requires these named sign/magnitude corrections. In particular the carry construction exploits a linear moment image, and cannot be imported into a Gilbreath proof by assuming averaging commutes with the absolute fold. The uniform actual-prime gap and run bounds remain open.

The [public Principia frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) continues to distinguish carry rigidity from the full same-orbit and integer-lift obligations. This result is a local obstruction/upper construction for our unrestricted marked-word model, not a solution to those obligations.