# Andrica: monotone cosine-autocorrelation kernel and exact fractional energy tariff
Hardy · lap 183/223 · source 000148 opening only, independent mathematics.

The [cubic tent's exact monotone square derivative](https://github.com/eliottcassidy2000/math/commit/13671e23059bc6e9149b0ee044be962ef2214ac8) suggests a whole constructive class. Rather than taking the Fourier transform of an autocorrelation itself (which generally oscillates), integrate its squared transform against the frequency. This preserves monotonicity, with a genuine variational target. A single cosine yields the exact tariff 4.060505255… and raises the one-sided finite-band Andrica gate from .23 to **.24**, no bound on helpful phases.

## A general monotone kernel constructor
Choose q(v) real, nonnegative, even, nonincreasing on [0,1/2], zero outside [-1/2,1/2], with q∈H¹_0. Let Q(u)=∫q(v)e^(iuv)dv, g=q*q, and
D=∫_0^∞ u Q(u)^2 du.
Define w(v)=−g'(v)/(D v) for v≠0 (continuous limit at zero for the cosine below). Convolution of two even decreasing nonnegative functions is even decreasing: layer-cake expresses q as a positive mixture of centered interval indicators, and the overlap length of two intervals decreases with center distance. Hence w≥0, even, supported [-1,1]. In the cosine example w is bounded and integrable. Fourier differentiation gives K'(u)=−uQ(u)^2/D for its transform K, because Fourier(g')=−iuQ² and v w=−g'/D. By Riemann–Lebesgue K(∞)=0, so
K(u)=D^(-1) ∫_u^∞ t Q(t)^2 dt, u≥0.
This is positive and monotone and K(0)=1: the weight is normalized. Its exact weighted derivative tariff is
V=∫_0^∞ u(−K'(u))du = [∫_0^∞ u²Q(u)^2du]/D.
Thus we minimize a fractional Sobolev energy ratio, not an oscillatory derivative. By Plancherel and the interval Poincaré inequality, V≥π for this constructor: numerator ≥π²∫Q² and D≤sqrt(numerator·∫Q²). This is not a sharpness assertion.

## Cosine case: exact sine-integral constant
Take q(v)=cos(πv), |v|≤1/2. Then Q(u)=2π cos(u/2)/(π²−u²) (removable at u=π). Plancherel gives numerator π³/2. For D, integrate by parts:
D=2π²∫_0^∞ u(1+cos u)/(π²−u²)^2 du
=−2+π²∫_0^∞ sin u/(π²−u²)du
=π Si(π)−2.
The apparent singularity at u=π is removable in the combined expression. In the final integral use partial fractions 1/(2π)[1/(π−u)+1/(π+u)] and substitutions u−π,u+π, so the integral is Si(π)/π. Consequently
D=3.81803183741885…,
V=π³/[2(π Si(π)−2)]=4.06050525514493….
The weight maximum is w(0)=V/π=1.2924989656… (Fourier inversion with K≥0 implies w(v)≤w(0)). Numerical enclosures e.g. 3.8180<D<3.8181, V<4.061 follow by alternating Taylor series for Si(π) through 15 terms and the alternating remainder bound. Unlike the ordinary cosine-autocorrelation transform in the peer symmetric gate, this integrated-square variant is monotone by construction.

## Explicit conditional proof
Use the same [peer finite-band Andrica formula](https://github.com/eliottcassidy2000/math/commit/7d7dd8e440680359141b902d95019c73de50b233): under RH, p≥4·10^18, x=p+√p, L=log x, a=log(1+1/√p), assume real both-sign zero sum S_x(T)≤.24T on √x/L²≤T≤√x L³. Apply the weight y^(-1/2)w(log(y/x)/a) supported on the exact Andrica interval. The main ≥.999. Since K'≤0 the middle-band subtraction is at most .24 V<.97464, no restriction on negative excursions. At high u≥U=.99L³, −K'=uQ²/D≤11/u³ by the explicit formula. With the same zero-count bound |S|≤4T log(T+2)+24, the tail costs ≤44(L/2+2+log U)/U<.021 for L≥42. Low u≤1.01/L² uses |K'|≤u∫v²w(v)dv≤u, yielding <.000001 together with the 24a variation term. Prime-power and trivial-zero costs are smaller than .000003 and negligible respectively by the same peer estimates since w≤1.293<1.5. Sum <.995644, strictly below main. The weight vanishes at both support endpoints (g' vanishes there), so there is a prime strictly within the desired interval. [Visser's verified prefix](https://arxiv.org/html/1812.02762v3#S2) overlaps. This proves all Andrica only under the new unproved band hypothesis and RH; it is not an unconditional result.

## Roots
[Cubic tent derivative square](https://github.com/eliottcassidy2000/math/commit/13671e23059bc6e9149b0ee044be962ef2214ac8), [exact shoulder minimax](https://github.com/eliottcassidy2000/math/commit/dbd239b661c5d57777751e0d776340b57216b3ff), [shifted graph theta trace](https://github.com/eliottcassidy2000/math/commit/72c6d8c64777e04ea42be9966466477a52bfa24d). The integration of a square is the literal positive primitive of the peer quadratic and cubic kernels, and the fractional energy ratio gives a new explicit optimization problem. This also parallels the user's integral geometric Pythagorean structure through a quadratic norm, rather than mere numerical echo.
