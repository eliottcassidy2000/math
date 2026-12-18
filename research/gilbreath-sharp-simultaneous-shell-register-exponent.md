# Sharp power frontier for thin primorial shells with growing residue registers

This extends [the shrinking-shell count](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) and [the fixed marked-register law](https://github.com/eliottcassidy2000/math/blob/6b6c3d7d3a24653af438c4b82dded9d9fd69008c/research/gilbreath-shrinking-shell-marked-exponent-residue-law.md). This is a statement about wheel phases, not about actual consecutive primes.

## The frontier

Fix distinct primes p_1,...,p_k, k≥2, weights a_i=log p_i, d=k−1, and ratios α_i=a_i/a_k for i≤d. Write ||x|| for distance to the nearest integer. Define the simultaneous exponent ω by

    ω = limsup_{q→∞} −log(max_{i≤d} ||qα_i||) / log q.

The pigeonhole principle applied to the d-dimensional torus gives ω≥1/d, and [Matveev's linear-form bound](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper) on even one ratio makes ω finite. No assumed value of ω is needed.

Let T=log X, ℓ=T^(−σ) with σ≥0, and allow every integer modulus 1≤m≤T^γ for 0≤γ<1. For any residue vector r modulo m, count positive exponent vectors e≡r with T−ℓ < Σ a_i e_i ≤ T. If

    σ+γ < (1−γ)/ω,

the count is uniformly asymptotic to

    ℓ T^d / (m^k d! ∏ a_i).

In every such residue class the named log shares a_i e_i/T and the scaled shell depth (T−Σa_i e_i)/ℓ jointly converge to independent uniform simplex and uniform interval laws. Uniformity here means over the allowed m and r for each fixed continuity set in the limiting law. Multiplying drift by any fixed positive factor just translates T, so each signed drift uses the same criterion.

Conversely, if σ+γ > (1−γ)/ω, there are arbitrarily large real T at which a permitted residue class (already r=0) has an empty shell. Thus this is the exact strict power frontier for a relative asymptotic uniform in the shell position and class. Equality is not decided by this result. For m=1 and k=2 the critical exponent is 1/(μ−1), where μ is the irrationality exponent of log p_1/log p_2.

## Proof of the positive direction

Choose positive representatives 1≤r_i≤m. Set e=r+mz with z≥0 and put R=(T−a·r)/m, w=ℓ/m. Uniformly over classes, R∼T/m, and w≳R^(−ν) for ν=(σ+γ)/(1−γ). Take τ>ω and β>ν with βτ<1. By the definition of ω there is c>0 such that max_i ||qα_i||≥c q^(−τ) for all q≥1. Unique prime factorization rules out zero distances.

For each z'=(z_1,...,z_d) and w<a_k, the remaining exponent z_k, without its nonnegativity constraint, is unique when it exists. Existence is exactly the circle interval condition on α·z' with interval length u=w/a_k and translated endpoint determined by R/a_k (the choice of half-open endpoints does not affect the estimates). If z'/R is in a fixed compact interior subset of D={x_i≥0, Σ_(i≤d) a_i x_i≤1}, that exponent is automatically nonnegative for large R.

For f a smooth nonnegative compactly supported weight on R^d, put

    S_q = Σ_(z'∈Z^d) f(z'/R) exp(2πi qα·z').

Taking A finite differences in the coordinate with largest ||qα_i|| yields

    |S_q| ≪_(A,f) R^d (R max_i ||qα_i||)^(−A).

Indeed each difference costs O(1/R), has O(R^d) terms, and divides the Fourier sum by one factor of |1−exp(2πi qα_i)|. Thus for 1≤|q|≤H=⌊R^β⌋ we have |S_q|≪R^d R^(−A(1−βτ)). The trivial bound |S_q|≪R^d holds for all q.

Sandwich the translated interval indicator between smooth periodic weights by expanding/shrinking the interval at both ends by εu and convolving with a nonnegative smooth bump of mass one supported inside (−εu,εu). For fixed 0<ε<1/4 their means are u(1±2ε) and their Fourier coefficients are O_(A,ε)(u(1+u|q|)^(−A)). The small-frequency contribution is o(u R^d) by choosing A with A(1−βτ)>β. The large-frequency contribution is likewise o(u R^d), since H u grows as a positive power and Σ_(q>H)(u q)^(−A)≪H(Hu)^(−A). The zero mode is u(1±2ε)R^d(∫f+o(1)), by a Riemann sum. Let ε go to zero after R tends to infinity.

Smooth minorants supported inside D and majorants covering D bound the count; the projected domain for z_k≥0 is contained in D, and fixed interior minorants do not lose a boundary contribution of positive volume. The resulting leading constant is uR^d vol(D)=wR^d/(d! ∏a_i). Fixed share cuts can be handled by the same spatial sandwich since the share map has O(1/R) boundary shifts, uniformly in r, and the depth cuts use a fixed subinterval fraction of u. Boxes in these variables determine joint convergence, with the affine projection of D giving the uniform simplex law.

## Why collectively resonant denominators leave empty shells

Under strict reverse inequality choose ν_0<ω with (σ+γ)ν_0>1−γ. Infinitely many q satisfy max_i ||qα_i||≤q^(−ν_0). For such q, take R_0=c q^ν_0 for a sufficiently small fixed c>0. All z≥0 with Σa_i z_i in [R_0,R_0+2a_k] have Σ_(i≤d)z_i≪R_0, and hence

    || q (Σa_i z_i)/a_k || ≤ (Σ_(i≤d)z_i) q^(−ν_0) < 1/10.

There are gaps of length comparable to 1/q in [R_0,R_0+a_k], between consecutive neighborhoods of the mesh a_k Z/q. Take m=max(1,⌊R_0^(γ/(1−γ))⌋) and set T=mR_* with R_* the center of one such gap. This meets m≤T^γ, including γ=0. In class zero the shell divides by m to width w=T^(−σ)/m ≪ R_0^(−(σ+γ)/(1−γ))=o(1/q), so it lies entirely in the gap. The obstruction applies also with positive exponents since it allowed all nonnegative z.

## What this combines, and what it does not give

* [June Farey/continued-fraction resonance census](https://github.com/eliottcassidy2000/math/commit/abe75417c85f503fb5bbcb0ddc6f5031d86e5c74): keep a resonant denominator as a named obstruction, rather than averaging it away. Here the lower-bound witness is a simultaneous near-return.
* [September LRC14 raw-carrier Fourier duality](https://github.com/eliottcassidy2000/math/commit/70c3fa22057de7bda5a4aae3125c442539512a18): retain the lattice carrier when switching to its frequency description. Here spatial smoothing makes a single nonresonant coordinate sufficient, and the empty-window construction explains why all coordinates matter.
* [November ribbon-transfer lattice/coset audit](https://github.com/eliottcassidy2000/math/commit/5a39e13d57f2207c8deb489d33eecce3ec68579d): keep the marked address through a coset rescaling rather than reading only the pooled volume. That rescaling taxes both height and width, giving σ+γ versus 1−γ.

In the [exact signed pairing](https://github.com/eliottcassidy2000/math/blob/ad328118dda59fc49a421e5b1fcc2749548f3c46/research/gilbreath-primorial-sign-drift-pairing-exact-facet.md), the exponent-one facet should use its own smaller-support criterion before taking a relative asymptotic. With support size at least two it is covered by the same theorem, not by simply copying the bulk exponent; a singleton facet has a fixed log mesh. We do not estimate the numerical optimum ω, settle the critical line, or bound Gilbreath's prime-2 wall.

## Exact criterion without a power margin

This strengthens the strict frontier and generalizes [the simultaneous discussion's two-prime convergent criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31bc7eebc96a3fa2bb4dd762363360887981d4/abstract-concepts/gilbreath-two-prime-shell-exact-rotation-threshold.md) to any number of fixed named primes. For any τ>0 the following are equivalent:

1. There is c>0 such that max_i ||qα_i||≥c q^(−τ) for all q≥1.
2. The joint law holds in every unmarked shell with ℓ→0 and ℓ T^(1/τ)→∞.

Condition 1 also guarantees the marked law uniformly along any sequence with T/m→∞ and (ℓ/m)(T/m)^(1/τ)→∞, for 0<ℓ≤1. At τ=1/d this is exactly simultaneous bad approximability; it is not asserted for these log ratios.

For sufficiency, the frequencies qα for 1≤q≤H in the d-torus are c H^(−τ)-separated in sup norm, also from zero, by applying condition 1 to differences. Dyadic annuli of radius 2^j cH^(−τ) about zero have at most O(2^(jd)) such points by disjoint small cubes. For A>d, the finite-difference estimate therefore gives the *summed* bound

    Σ_(1≤q≤H) |S_q| ≪ R^d (R H^(−τ))^(−A).

Take H=⌈1/u⌉ and then double it repeatedly in the smooth Fourier sandwich. On the j-th doubled block the Fourier coefficient is O(u 2^(−Bj)), with any B>Aτ. The entire nonzero-mode contribution is O(u R^d (R u^τ)^(−A)), with constants depending on ε and f. This tends to zero relative to uR^d whenever uR^(1/τ) tends to infinity. The same spatial and depth sandwiches give the joint law in every residue class after the exact rescaling.

For necessity, if condition 1 fails, take q→∞ with δ_q=max_i ||qα_i|| and q^τ δ_q→0. Set R_0=c'/δ_q with a sufficiently small fixed c'>0. The same strip argument leaves holes of width ≍1/q. Choose ℓ to be a fixed sufficiently small multiple of 1/q and center the window in one of the holes. Then ℓ→0 but ℓ T^(1/τ)→∞, while the normalized count is zero. This criterion covers the universal diverging-width regime at τ=ω; it does not settle a fixed constant multiple of the critical width.
