# Sharp conditioning of the locked far-edge twin rectangle

The [locked cross rectangle](https://github.com/eliottcassidy2000/math/blob/c0fc9c6ff9149509f0a5ac31c4937532b02f411b/research/hardy-littlewood-parallel-quadruples-far-edge-cross-rectangle.md) and [delay ratio classification](https://github.com/eliottcassidy2000/math/blob/8fbc9a8c5c4e3f86720d0d176e3f8cb0e5b49e2c/research/hardy-littlewood-far-edge-rectangle-exact-delay-ratio-classification.md) identify valid cuts. For the locked design α=β^k, how expensive is placing the test near the far edge? The exponential path bound is not intrinsic. Write a=1−β and assume 1/2≤β<1, k≥2. The optimal first-order amplification of **relative rectangle error** into normalized count error is
```
a · ||(1−βz+a z^k)^(-1)||_(Wiener)  ≍  (1+ak)^2,
```
uniformly in β,k; the Wiener norm means the sum of absolute Taylor coefficients. Thus aiming all separations above (1−η)X costs optimally order log²(1/η) in this locked class, not an inverse power of η. This is conditioning of the reduction, not a prime estimate.

## Linearization, exact norm, and arithmetic units

Suppress the asymptotically negligible log-ratio factors in normalizing the prime model, and write x(t) for normalized cumulative count, τ=−logβ. The relative rectangle error is
```
r(t) = x(t−kτ)[x(t)−βx(t−τ)]/a − 1.
```
For u=x−1, and the backward shift U by τ, the exact relation in the bounded asymptotic quotient is
```
a r = L(U)u + (U^k u)(u−βUu),   L(z)=1−βz+a z^k.
```
The earlier signed cancellation implies ||u||∞,limsup=O_(β,k)(||r||∞,limsup) for sufficiently small relative errors: the upper sieve or bounded-count hypothesis and a positive rectangle lower bound put x in a compact positive interval, then use the prior contraction for log x with O(r) forcing. Consequently replacing u by a L(U)^(-1)r costs only O_(β,k)(||r||²). L has no zeros on |z|≤1: inside use β|z|+a|z|^k<1, and on the circle zero would force z=1 and z^k=−1 simultaneously. Thus the reciprocal series is absolutely summable, with an exponentially decaying tail for fixed parameters.

The norm is sharp to first order in monotone count models. Choose a periodic grid input b∈[−1,1] whose past samples at a chosen point agree with the signs of the first J inverse coefficients; a grid period longer than J permits this. Extend it by continuous piecewise-linear interpolation in t. Then v=aL(U)^(-1)b is periodic Lipschitz and achieves the sum of the first J magnitudes at that point up to the omitted tail. Scale x=1+εv; for small ε depending on the fixed design and b this is a normalized monotone count with at most one increment per integer after floor rounding, since the smooth main clock has positive bounded logarithmic derivative and vanishing derivative in X. The relative rectangle error is εb+O(ε²) in the quotient. Take J large to approach the exact constant. This is the signed-cumulative analogue of the [positive block-pool norm](https://github.com/eliottcassidy2000/math/blob/0dd84f8f342402fa89d39e96ef4e84198eb74300/research/hardy-littlewood-positive-block-pools-parity-rigidity-and-sharp-noise.md).

## Upper bound by overlapping renewal delays

Factor
```
L(z)=(1−βz)(1+Q(z)),       Q(z)=a z^k/(1−βz).
```
Q is the probability generating series for k plus a geometric variable with mass aβ^j on j≥0, mean k+β/a. For j≥2, Q^j is a shifted negative-binomial mass function. It is unimodal by its successive coefficient ratios, and its maximum is O(a/√j) uniformly for β≥1/2. Indeed Fourier inversion bounds that maximum by the integral of |a/(1−βe^(it))|^j, which is bounded by integrating (1+C t²/a²)^(-j/2) on the real line, giving O(a/√j).

For a unimodal integer probability, shifting by one costs its maximum atom in total variation, by telescoping its increasing and decreasing sides. Shifting by ℓ costs at most ℓ times as much. Averaging the additional Q step therefore gives
```
TV(Q^j,Q^(j+1)) ≪ (1+ak)/√j.
```
Choose J an even integer ≍(1+ak)^2, with sufficiently large absolute multiplier, and define R=(Q^J−Q^(J+1))/2. Its Wiener norm is at most 1/2. The quotient (1−R)/(1+Q) is a polynomial in Q of degree J with coefficients bounded by one, by geometric division. Therefore (1+Q)^(-1)= [(1−R)/(1+Q)](1−R)^(-1) has Wiener norm O(J). The remaining factor (1−βz)^(-1) has norm 1/a. This proves the upper bound.

## Matching lower bound from the almost-alternating frequency

Since L(1)=2a, a||1/L||≥1/2. This suffices for bounded ak. For ak sufficiently large, choose y close to π with
```
a sin y = β sin(y/k),       π−C/(ak) ≤ y ≤ π
```
using continuity with a sufficiently large absolute C. At θ=y/k the imaginary part of L(e^(iθ)) vanishes. Its real part is
```
a(1+cos y)+β(1−cos θ) ≪ a/(ak)^2 + 1/k² ≪ a/(ak)^2.
```
A Wiener norm dominates every boundary value, giving the lower bound. A sinusoidal count perturbation at this frequency already witnesses the order; no choice of reconstruction can erase it.

## Optimal far-edge geometry in the locked class

All supplied separations exceed (β−β^k)X. To guarantee this is at least (1−η)X requires a+β^k≤η. For η small, this forces ak≳log(1/η) because −logβ≍a. Conversely a=η/2 and the smallest k with β^k≤η/2 give ak≍log(1/η). Hence the best small-error relative amplification at far-edge width η is Θ(log²(1/η)). This optimization does not assert constants uniform in the nonlinear transient when η and the arithmetic error tend to zero simultaneously, or optimality among unlocked or multi-rectangle designs.

[Exact polynomial and Taylor-coefficient replay](checks/twin-locked-rectangle-renewal-polynomial.js). The replay illustrates the renewal identity and inverse coefficients; the uniform norm bounds follow from the analytic proof.
