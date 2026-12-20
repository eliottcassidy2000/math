# An exact short-prime budget for positivity in the BSD band readout

This is a Fourier-design consequence of the [BSD moving-band trace calculation](https://github.com/eliottcassidy2000/math/blob/1773b0438ad21c21c2ce0b81e7ab3855906c52af/research/riemann-bsd-proof-map-tournament-band-pass.md). It prices one way of recovering a nonnegative zero-side test. It does not prove the RH input, rank equality, or a zero gap. The manuscript’s [analytic companion](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L345-L379) explains why triangle windows and a nonnegative zero-side weight matter.

## Why a genuine moving band is not a universal positive test

Let K_T(u)=(T−|u|)_+. With Fourier convention exp(−i u ξ), its transform is T² sinc²(T ξ/2), where sinc x=sin(x)/x. The evenified band at center ±2T has transform cos(2T ξ) times this nonnegative envelope. Thus its off-center zero contributions generally have no predetermined sign. More generally no nonzero continuous compactly supported test vanishing near zero can have nonnegative Fourier transform: it would be positive definite and would satisfy |h(u)|≤h(0)=0. In the translate family below this also follows immediately from averaging a nonnegative trigonometric polynomial. This is an obstruction to an all-frequencies sign argument, not an assertion that some particular elliptic spectrum realizes a chosen sign.

## Minimal zero-lag triangle with n allowed positions per side, counting zero once

Allow translates of K_T at 2jT for j between −(n−1) and n−1; their interiors are disjoint. Choose real symmetric coefficients a_j=a_(-j), normalized by Σ a_j=1 so the rank term has the same response at central frequency as a single triangle. The transform is the nonnegative envelope times P(2T ξ)=Σ a_j exp(2ijTξ). Thus a nonnegative all-frequencies transform is equivalent to P≥0, by continuity even where the envelope vanishes.

The minimum possible zero-lag coefficient under this constraint is **1/n**, even allowing signed coefficients. Indeed the average of P on the n equally spaced points 2πℓ/n equals a_0 by degree ≤n−1. Since P(0)=1 and all other samples are nonnegative, a_0≥1/n. Equality is attained by the Fejér window

    P(θ)= |Σ_(j=0..n−1) exp(ijθ)|²/n²,
    a_j=(n−|j|)/n²   (|j|≤n−1).

For n=1 this is the original triangle. For n=2 the central coefficient is 1/2 and each band coefficient 1/4; the multiplier is (1+cos(2T ξ))/2. At fixed T, reaching a central coefficient at most 1/n by this design requires prime-power log lengths out to (2n−1)T. The central component still includes small prime powers, at reduced weight, while the signed single-band formula removes them exactly.

Under the elliptic RH input, applying an actual explicit formula with this test has a nonnegative zero-side kernel after expressing the prime sum with the usual archimedean and conductor terms. The bound above quantifies the unavoidable local term in *this specified translate menu*, independently of those other terms. It is not a claim of optimality over arbitrary explicit-formula weights.

## Archive checks

- [Paley covariance rounding](https://github.com/eliottcassidy2000/math/blob/76a36896cc88926aff66b1ce10a6e5768e6abada/research/lagrange-paley-covariance-exact-asymptotic-rounding-threshold.md): a signed trigonometric filter suffices for an asymptotic rounding rule; demanding a universal sign here is a different requirement.
- [Zero-detour versus worst-case bridge design](https://github.com/eliottcassidy2000/math/blob/1cb3539e688d646a3c32c8757e19b57bc8b16b07/research/riemann-gold32-three-gates-no-stochastic-optimum.md): an average readout and a worst-case guarantee can force different banks. Here the inequality on the central coefficient is the exact worst-case price.
- [The Paley half-prime rank alias](https://github.com/eliottcassidy2000/math/blob/a4a2e0bdc7add144c550af97ed05eb4d50bd2984/research/riemann-paley-half-prime-traces-isogeny-and-cm-rank-alias.md): changing weights cannot create data on a missing prime class. The small-prime weight problem here instead assumes all relevant prime lanes are available.
