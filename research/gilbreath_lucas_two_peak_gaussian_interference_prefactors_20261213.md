# Two Fourier peaks: the fair pair-tile prefactor remembers parity

Atlas intake: [Gaussian angle and side-channel separation](https://github.com/eliottcassidy2000/abstract-structures/commit/818c517c3bce0dfc4b7ba7eb6b36ce3c1ca8931c), [full pair tiling](https://github.com/eliottcassidy2000/abstract-structures/commit/6f4b4fbc4679b04ef4c55d4e5e9ca829f7916cfc), and the [one-peak quartic-cubic constant](https://github.com/eliottcassidy2000/math/commit/b9c850cfbc2387a69e086339a1af1098de640e82). The two ordinary Gaussian peaks are not independent contributions to the absolute coefficient sum.

## General two-peak Gaussian rule

Let a fixed real coefficient polynomial H have unit-circle maximum R>0 at exactly ±θ, 0<θ<π. At the positive peak write H(e^(iθ))/R=e^(iα) and the local log relative to that value as iμt−wt²/2+O(t³), with Re w>0. Conjugation supplies the other peak with the same center slope μ and conjugate curvature. Put
`G(x)=(2πw)^(-1/2) exp(−x²/(2w))`.
For coefficient index k and x=(k−mμ)/sqrt(m), Gaussian rescaling of the Fourier integral yields, uniformly on compact x-windows,
```
[z^k] H(z)^m/R^m =
 (2/sqrt(m)) Re{ exp(i(mα−kθ)) G(x) } + o(m^(-1/2)).
```
The discarded region is uniformly negligible after widening the x-window: squared Parseval mass is O(m^(-1/2)), centered derivative mass O(m^(1/2)) by the Gaussian local bound, and weighted Cauchy–Schwarz outside |k−mμ|>B sqrt(m) gives O(B^(-1/2)).

If θ/π is irrational, the coefficient ℓ¹ norm divided by R^m converges to
```
(4/π) ∫ |G(x)| dx = (4/π) sqrt(|w|/Re w).
```
The phase kθ is equidistributed independently of the slow coordinate x, uniformly in the offset mα. For example approximate |cos| uniformly by a trigonometric polynomial, use bounded geometric sums for each fixed nonconstant mode on intervals of k, and approximate the slowly varying Gaussian phase and amplitude by a step function on compact x-windows. The spatial residue is thus integrated before the absolute coefficient norm is added.

If θ/π is rational of denominator h, use the residue classes mod h instead. Along any subsequence with δ=mα mod π tending to δ₀, the limit is
```
(2/h) Σ_(j=0..h−1) ∫ |Re(e^(i(δ₀−jθ))G(x))| dx.
```
This is a finite *interference* average and need not be independent of δ₀.

## Fair pair tiles: distinct even and odd constants

For H(z)=(1+2z−z²)/4, the peaks are at θ=π/2, R=1/sqrt(2), α=π/4; μ=1 and w=(1−i)/2, as seen from e^(−it)H(e^(it))=(1−i sin t)/2. Write Z standard normal and f(u)=|cos u|+|sin u|. Then the limiting normalized rejection along m≡e mod 2 is exactly
```
C_e = 2^(1/4) E[f(eπ/4+π/8−Z²/2)].
```
Numerically C_0≈1.46732, C_1≈1.58310 (quadrature only for these decimals). They differ analytically. Expand f(u)=4/π−(8/π) Σ_(l>=1) cos(4lu)/(16l²−1). The expectation of the oscillatory term is Re(i^l (−1)^(el)(1+4il)^(-1/2)). Thus C_1−C_0 is a positive scalar times the sum of these real parts over *odd* l with denominator 16l²−1, taking e=0. At l=1 the contribution exceeds 1/90: atan(4)>π/3 so its sine-half factor is >1/2 and 17^(-1/4)>1/3. The absolute tail over odd l>=3 is at most Σ_(l>=3)(30 l^(5/2))^(-1) <= ∫_2^∞ (30x^(5/2))^(-1) dx <1/90. Hence C_1>C_0.

This is the unrestricted shell optimum; by the cited pair-tiling Hall theorem it is also attainable by the optimal adaptive one-swap rule. The parity split is a prefactor effect, not a change of exponential rate. It contrasts with the fair triple critical peak, where the two stationary contributions are averaged on a different scale and yield an m^(1/8) premium.
