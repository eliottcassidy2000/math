# Recover endpoint direction from a bispectrum

For the real-power measures of [Wang](https://arxiv.org/html/2612.20263v1), use the [fixed-frequency endpoint asymptotic](real-power-rotating-arc-leading-profile.md). Put r=2^(1−θ)>1, a=α N^θ, b=α(2N)^θ and δ=b−a mod 1. For h=1,2 the normalized Fourier coefficients W_h=−2πihαθ N^θ μ̂_N(h) satisfy W_h=r e(−hb)−e(−ha)+o(1).

The energy |W_1|² gives cos(2πδ) to o(1). The translation-invariant product W_1² conjugate(W_2) recovers the missing orientation. In fact with z=e(−δ), its leading value is (rz−1)²(r z^(−2)−1). Expanding gives r³−1−r²z²−2r²z^(−1)+2rz+r z^(−2), with imaginary part

    2r(r+1) Im(z) (1−Re(z)).

Away from the self-reflected phases 0 and 1/2 this distinguishes δ from −δ. More generally these two real observables recover the oriented moving phase to o(1) on the circle: their limiting map is a continuous injection from a compact space, so its inverse on its image is uniformly continuous. This does not claim uniform sign stability arbitrarily close to the two self-reflected phases.

The forward half-circle read used for circular tournament degree has a zero second harmonic. An extra arc length l with 2l nonintegral gives W₂, exposing the missing comparison. This is a phase recovery statement for the real-power block, not an extension of the exponential sum bound to primes.
