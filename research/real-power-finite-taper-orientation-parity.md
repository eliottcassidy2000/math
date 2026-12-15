# Finite-order tapers: when the signed three-arc read survives

The [sharp-block three-arc statistic](https://github.com/eliottcassidy2000/math/blob/b4786e7b8278acfb46f3aef4efcbae3e800fcaf6/research/wang-real-power-signed-three-arc-bispectrum.md) distinguishes the one-summand real-power cloud from its reflection for every endpoint phase. A [smooth interior taper](https://github.com/eliottcassidy2000/math/blob/7a6a1e0ad383ab8fefe55b6995b851addb269eb8/research/wang-smooth-weights-remove-endpoint-discrepancy-term.md) removes all coherent low frequency endpoint terms. Between these cases there is a parity distinction.

Give αn^θ, N≤n<2N, weight proportional to w(n/N), where w(t)=((t−1)(2−t))^r for integer r≥0, α>0 and 0<θ<1. Let F_h be its Fourier coefficient with plus-sign convention, m=r+1, ρ=2^((1−θ)m), x=αN^θ, y=α(2N)^θ, and K=r!/((αθ)^m ∫₁²w). At each fixed nonzero integer h,
```
N^(mθ) F_h =
   K [ρ e(hy) − (−1)^r e(hx)]/(2π i h)^m + o(1).
```
Here e(t)=exp(2πit). To prove the integral formula, pass to the phase coordinate t^θ; the first possibly nonzero amplitude derivatives are at order r at both ends. Their values are w^(r)(u)/(θ u^(θ−1))^m at u=1,2. The boundary term has the integration-by-parts sign (−1)^r, and w^(r)(2)=(−1)^r w^(r)(1)=(−1)^r r!, giving the formula. One further integration bounds the remainder by O(N^−((m+1)θ)). The normalized sum has the same leading term: Euler–Maclaurin boundary derivatives vanish for orders below r, and at order j≥r have size O(N^((j−r)θ)), multiplied by N^−(j+1). These terms are O(N^−(r+1)). A fixed sufficiently high remainder order J is O(N^−J(1−θ)), also smaller than the leading term. The weight normalization tends to ∫w.

With z=e(y−x), the translation-invariant product F₁² conjugate(F₂) thus has leading endpoint factor
```
(ρz−(−1)^r)^2 (ρ z⁻²−(−1)^r)
```
times a nonzero constant of phase i^−m. The same product is a three-arc coefficient, with a nonzero real multiplier, for centered arcs of length 1/3.

* **Even taper order r:** m is odd, so the imaginary part of the physical coefficient is a fixed signed multiple of the real part of this endpoint factor. As in the sharp-cutoff case this real part is at least (ρ−1)^3 for all z. The signed reflection test survives uniformly, now at scale N^−(3mθ).
* **Odd taper order r:** m is even and the leading physical factor's imaginary part is a real multiple of 2ρ(ρ−1) sin(t)(cos(t)−1), with z=e^(it). It vanishes at aligned and opposite endpoint phases and has opposite signs on the two intervening semicircles. Such phases are all approached along subsequences: α(2^θ−1)N^θ is unbounded with increments tending to zero. Thus there is no uniformly nonzero signed leading test of this same form at scale N^−(3mθ).

The claim is only about fixed frequencies. It does not give a sharp discrepancy bound for finite-order tapers, and does not impose any phase or cancellation estimate on prime-supported folds. It distinguishes the endpoint **order** from the mere presence of a taper, just as the [missed-interaction register](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) distinguishes a signed comparison from its magnitude.
