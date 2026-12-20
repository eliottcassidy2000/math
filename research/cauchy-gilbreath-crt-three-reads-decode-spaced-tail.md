# Three aggregate reads recover the whole separated CRT tail

Keep Gauss's [actual mass and two product ratios](https://github.com/eliottcassidy2000/math/blob/74ffdaffa6f847d1047162c8d6e12f492bfc66a4/research/gauss-gilbreath-crt-joint-mass-ratio-envelope.md): m=Σx_i, R=T₂/T₁, H=T₄/T₁, where T_j=∏(1−jx_i). On decreasing tails of distinct shifted-prime reciprocals beyond the effective cutoff Q that satisfy [Shannon's spacing](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md), the triple (m,R,H) is **injective**. In fact it decodes the first two selected primes by rounding the two largest roots of one cubic. No greedy-continuation assumption is needed. If comparing different prefixes with equal complete mass, the tails can still have different ratio reads; this is not a universal tie decision.

## Build the cubic

Set C=8192 and q=1/Q; assume x_1≤q and x_(i+1)≤C x_i^(4/3). Here q<2^(-1000) and ratios are below 1/4. For a finite tail pad with zeros. Let e_k be the elementary symmetric sums of the positive weights. Solve the two linear equations

    (4−R) E₂ + (R−8) E₃ = R(1−m) − (1−2m),
    (16−H) E₂ + (H−64) E₃ = H(1−m) − (1−4m),

and let F(z)=z³−mz²+E₂z−E₃. The determinant is 48R−4H−128, of magnitude at least 80. With at most three positive weights, the equations are exact and F already has the requested roots.

For at least four weights let A=x_1 x_2 x_3 x_4. Geometric domination gives e_4≤(4/3)^4 A<4A: bound each ordered position in the sum of products by the sum of weights from the corresponding index onward. For k≥4, e_(k+1)≤e_k Σ_(i≥k+1)x_i≤(4/3)x_5 e_k; this also follows by dropping the largest index from each product. Thus the terms beyond degree three in each product T_j, j=1,2,4, have absolute sum at most 2 j⁴e_4. The right-hand-side errors of the two equations are bounded by 34e_4 and 514e_4. Inversion gives |E₂−e₂|,|E₃−e₃|≤100e_4.

## Certified root isolation

Compare F with G(z)=z³∏(1−x_i/z) at the endpoints z=x_i±η_i for i=1,2. Use

    η₁ = 300 A/x_1³,
    η₂ = 300 A/(x_1 x_2²).

They satisfy η_i<x_i²/2: for i=2 use η₂≤300 C^(10/3) x_2^(19/9) and q<2^(-1000); for i=1 use η₁/η₂=(x_2/x_1)². In particular z is within x_i/8 of x_i and lies between 0 and 1/512. The higher-order part of G has absolute sum at most 2e_4/z by the same geometric bound on e_k. The coefficient errors cost at most 100(1+z)e_4≤e_4/z, giving |F(z)−G(z)|≤3e_4/z<14A/x_i.

On those endpoints the tail factor from the fourth weight onward is at least 1−Σ_(j≥4)x_j/z>1/2. In the factorization z³∏_(j≤3)(1−x_j/z), the two other factors have product of magnitudes at least x_1²/4 for i=1 and x_1x_2/4 for i=2. Hence |G(z)|≥(300/8)A/x_i and its sign changes across x_i. F changes sign in both disjoint brackets. Its remaining root is smaller than the second bracket: the sum of roots is m, and the remaining root is at most (4/3)x_3+η_1+η_2<x_2/2 by the spacing. This identifies the two largest roots unambiguously.

For either decoded root z, |z−x_i|<x_i²/2 implies |1/z−1/x_i|<1. Shifted prime denominators are even, so round 1/z to the nearest even integer, then add 27. Below Q the argument is not claimed. Approximate reads with certified intervals suffice for the rounding of each positive leading mark, since these intervals have strict margins. Removing a decoded slot subtracts its weight from m and divides R,H by its two explicit factors. This proves injectivity by iteration, with zero remaining mass distinguishing a finite tail that has ended.

## Archive transfers

The [Paley triple's Euler-factor read](https://github.com/eliottcassidy2000/math/blob/d3604854300bb9fac967af323fb80e90e5f78ede/research/littlewood-paley-elliptic-euler-factor-and-drt-hasse-obstruction.md) suggests extracting coefficients from aggregate observables rather than identifying local entries directly. The [affine-plane three-view tomography](https://github.com/eliottcassidy2000/math/blob/d3604854300bb9fac967af323fb80e90e5f78ede/01-canon/theorems/THM-3076-finite-affine-plane-line-quotient-tomography-and-p2-three-view-law.md) supplies the read-versus-reconstruction distinction; here the discrete spacing, not a finite affine-plane identity, restores the marks. The [coupled quintic escape margin](https://github.com/eliottcassidy2000/math/blob/d3604854300bb9fac967af323fb80e90e5f78ede/05-knowledge/results/kaczynski_hilbert16_coupled_quintic_escape_margin_20261212.md) suggests certifying opposite signs at bracket endpoints rather than estimating a global root error. No elliptic global rank, prime adjacency, or Gilbreath proof follows.
