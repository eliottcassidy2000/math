# The Bernoulli profile behind real-power sum discrepancy

This is a consequence of [Hongliang Wang's Theorem 1.1 and §7](https://arxiv.org/html/2612.20263v1), not an independent proof of the second-moment theorem. The latter supplies a tail bound; the leading term needs the **signed phase** of the low modes, which the second moment alone does not carry.

Fix α>0 and 0<θ<43/117. Let μ_N be the probability distribution modulo one of α(n₁^θ+⋯+n_k^θ) for independent uniform n_i∈{1,…,N}, and translate it by −kαN^θ to obtain ν_N. For k=2,3, uniformly in circular half-open intervals I,

    ν_N(I) − |I| = N^(−kθ) ∫_I f_k(x) dx + o(N^(−kθ)),
    f_k(x) = (−1)^(k+1) B_k({x}) / (k! (αθ)^k).

Here B_k is the usual Bernoulli polynomial. In particular the ordinary (not star) discrepancy has limiting constants

    N^(2θ) D_2 → 1 / (36√3 (αθ)^2),
    N^(3θ) D_3 → 1 / (384 (αθ)^3).

More generally the profile holds for every k≥2 for which the exponent-pair restriction in Wang's Corollary 1.3 is met *strictly*. At equality this argument does not give the little-o tail.

## Signed main term

Use e(t)=exp(2πit) and the positive sign convention for Fourier transforms of measures. For fixed nonzero h write S_N(h)=Σ_(n≤N)e(αh n^θ). Replacing the sum by the integral costs O_h(1+N^θ), via the integral of the modulus of the derivative. In the integral substitute t=x^θ and integrate twice by parts on x≥1. The upper endpoint gives e(hαN^θ) N^(1−θ)/(2π i hαθ), while the remaining terms are O_h(1+N^(1−2θ)). Thus the coefficient of N^(kθ)(ν_N−dx) tends to (2π i hαθ)^(−k). The absolutely convergent Fourier series for B_k gives the stated density and sign. In particular reflection changes the cubic signed profile while preserving the second moment.

## Tail: a strict scale gap is what upgrades an order bound to a profile

The triangle inequality in ℓ² applied to the dyadic n-blocks of Theorem 1.1 gives, for the full sum,

    H^(−1) Σ_(h∼H) |S_N(h)/N|² ≪ N^(−1)+N^(−2θ)/H².

Take T=N^(kθ+δ) with small δ>0. Below H*=N^(1/2−θ), the full pointwise bound |S_N(h)|≪N^(1−θ)/h for 1≤h≤H* follows by discarding n≤C h^(1/(1−θ)) and using the first-derivative test on the rest. The discarded length also satisfies that bound throughout this range. Thus after multiplying by N^(kθ) the weighted tail 1/h from M to H* is O(M^(−k)). For H≥H*, the normalized second moment per mode is O(N^−1). For k=2 its total weighted contribution is O(N^−1 log T). For k>2 multiply its dyadic bound by the remaining k−2 pointwise factors from Wang's (7.1). Summing the dyadic blocks gives, allowing a logarithm,

    O(log T · [N^(−k/2) +
              N^(−1+(k−2)(λ−κ(1−θ)−1)) T^(κ(k−2))]).

The first term comes from the reciprocal-h term in (7.1) at H*, and is little-o after scaling because θ<1/2. The second is little-o of N^(−kθ) for sufficiently small δ exactly under the stated strict exponent-pair inequality. At k=3 with (κ,λ)=(1/2,1/2), its exponent before the logarithm is −2+2θ+δ/2, and 5θ<2 throughout the moment range; k=2 needs only 2θ<1. In both cases T^−1=o(N^(−kθ)).

For the uniform interval conclusion sandwich each I by the usual degree-T Selberg interval polynomials (see [the coefficient bounds used in effective equidistribution](https://www.iiserkol.ac.in/~kaneenika/Effective-Equidistribution.pdf#page=7)). Their integrals differ from |I| by O(1/T), and every nonzero coefficient has magnitude O(1/|h|) up to T. Their Fourier coefficient errors relative to 1_I are O(1/T) by the L¹ bracket. Compare ν_N with the probability density 1+N^(−kθ) f_k, nonnegative for large N. First compare the fixed modes up to M, then take the tail bound and let M grow. This argument also treats exact arc endpoints. The translation does not affect the ordinary interval discrepancy: a wrapped interval is the complement of a nonwrapped one. The constants are the oscillations of B_3 and B_4 divided by 3!(αθ)^2 and 4!(αθ)^3; the two oscillations are 1/(6√3) and 1/16.

## What transfers

- [Random-arc variance](https://github.com/eliottcassidy2000/math/blob/4337b37e783f0991510cdc67fcaa931bee82ae1f/research/real-power-random-arc-second-moment.md): variance sees power, while the rotation and the direction of odd signed profiles require phase.
- [Local signed Pascal differences](https://github.com/eliottcassidy2000/math/blob/aa89ce1998f5bfe7aeadc8e75d5d882e8bcfcfbd/research/ramanujan_power_sum_local_pascal_discrepancy_crossover.md): sharing the index gives a different limiting model and cannot substitute for the convolution identity. Neither argument controls absolute differences of actual primes.
- [Cyclic hidden Fourier row](https://github.com/eliottcassidy2000/math/blob/66f66039a245dc563c106281c8c4c63327582de8/research/heraclitus_cyclotomic_integer_point_observability_and_ghost_20261215.md): a finite observable budget must be separated from the missing named phase. Here the endpoint explicitly supplies it; this does not give the analogous arithmetic frame.
