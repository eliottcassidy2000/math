# Sharp separation exponent for the fixed complex lag bank

2026-12-25. This improves [the Pell lag quantitative separation](https://github.com/eliottcassidy2000/each-problem/commit/fbb006c3eb8e0413241824576eaf13b104a660a9) after the [fixed-lattice decoder](https://github.com/eliottcassidy2000/math/commit/628a9d3c441c008439f17af8bb1b1f14e12018c9). We retain the same m+1 complex correlations and use no new lag.

Let μ,ν be positive measures with exactly m active nodes each on the unit circle, every weight at least w>0. Suppose distinct nodes in their union have chord separation at least Δ>0. If their supports differ, let N=|supp μ∪supp ν|≤2m. For any node λ belonging to exactly one of the supports,

    max_(0≤k≤m) |C_k(μ)−C_k(ν)|
       ≥ w·∏_(ζ∈union, ζ≠λ)|λ−ζ| / 2^(N−1)
       ≥ w (Δ/2)^(N−1).

In particular the uniform guarantee is w (Δ/2)^(2m−1), rather than the previous w(Δ/2)^(2m). It is often much larger when candidate supports overlap or the actual distances are substantial.

Proof. Let σ=μ−ν be the signed difference. Form the Laurent polynomial

    P(z)=z^(−m)∏_(ζ∈union, ζ≠λ)(z−ζ).

It has exponents from −m through N−1−m≤m−1. Negative moments are the conjugates of the positive ones because the original measures are real. Thus the entire integral is available using the original unchanged lag bank. Since P vanishes on all other union nodes, |∫P dσ|=|σ({λ})|∏_{ζ≠λ}|λ−ζ|≥w∏|λ−ζ|. Its coefficient absolute sum is at most 2^(N−1), so the stated inequality follows. Positivity and the lower weight bound guarantee the sole unmatched site's signed mass; no cancellation between other sites is possible because we annihilate the *union* rather than square a polynomial vanishing on one support. If supports are already equal, the same test gives per-weight recovery with exponent m−1.

The exponent 2m−1 is sharp in the general circle-separation model, even with truly positive weights. Choose 2m nodes λ_j=exp(i j θ), j=0,...,2m−1, with θ→0, and put μ on even j and ν on odd j with weights w binom(2m−1,j). Each has exactly m distinct sites and every weight is at least w. For every k the signed lag is

    C_k(μ)−C_k(ν)=w(1−exp(i k θ))^(2m−1).

Hence the maximum over 0≤k≤m is O_m(w θ^(2m−1)), while the minimum node separation is comparable to θ. The total masses agree, so knowing mass does not repair the exponent. This sharpness example concerns arbitrary phase configurations; it does not assert that consecutive Pell phases furnish such a 2m-cluster on the finite integer-label carrier.

For the Pell lag τ=2π/log(2+√3) and integer labels ≤B, use the verified peer lower bound Δ_B=4/(√(2+√3) log(2+√3) B²). The noise radius for distinguishing two different admissible supports is half the displayed lower bound. In particular the uniform B exponent improves to B^(−4m+2), while the sharpness of this B exponent specifically for integer labels remains open. A finite window error may be added as in the peer calculation. This is a finite mathematical measurement, not recording reconstruction or a zeta-zero assertion.

Archive mechanisms: [two-value Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95) retains named point evaluations; a finite-difference stencil on the alternating signed binomial row is the obstruction that a mere positive-amplitude cap cannot remove. The improvement comes from reading the signed difference with both conjugate halves of the same Toeplitz bank, not from extra measurements.
