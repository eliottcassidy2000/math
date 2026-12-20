# A large prime factor forces a pointwise gap even when the cofactor varies

For every odd base q with largest prime factor p, a non-reflected shortest five-site antidiagonal tie satisfies

    Δ + C ≳ p/sqrt(q),

where Δ=4h/3−s, h=(q−1)/2 and the positive constants are absolute. In particular, if p≥q^(1/2+ε), this gives a genuine q^ε lower bound on each of the seven irrational central branches, as well as on the rational and endpoint branches. Unlike the [fixed-cofactor theorem](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md), the complementary factor A=q/p is allowed to grow. This is pointwise and complementary to the [density-one square sieve](https://github.com/eliottcassidy2000/math/blob/31b996a0e4ba97565dad16c306c9781cfb95b081/research/pascal-five-site-density-one-near-root-gap.md).

Suppose the bound fails, so there is a sequence with M=1+|Δ|=o(p/sqrt(q)); we may pass to q→∞ by enlarging C and use the uniform O(1) upper edge to absorb negative Δ. This implies p→∞ and M=o(sqrt(q)). The endpoint case is impossible by the [four marked offsets](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md): one of those nonzero integers, each O(M), must be divisible by p.

In the central-2 case use R=q−2d and T=6b−q in the quantized orientation. Both are nonzero odd integers of size O(M), so neither is divisible by p for sufficiently large p. The even magnitudes b,d are therefore units modulo p, and the exact trace congruence gives p|ae. For the divisible odd slot z the normalized coordinate 2z/q is of the form 2j/A. Put u=2a/q, v=2e/q. The [normalized trace estimate](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) gives

    f_H(u)=O(M²/q),    f_H(X)=3HX²−(4H+24)X+36,

with H∈{14,16,…,28}, and similarly f_H(4/3−v)=O(M²/q). Thus the marked coordinate evaluates either f_H or the integral polynomial 3f_H(4/3−X) to O(M²/q)=o(A⁻²). A quadratic with integer coefficients evaluated at 2j/A cannot be strictly between zero and A⁻² in absolute value. It must vanish exactly. For H<28 its roots are irrational. For H=28 the only rational roots that can be approached in the allowable limiting profiles are u=1/3 or v=1. Neither equals 2j/A for odd A. This contradiction proves the claim. The width in the rational branch can also be bounded separately by its existing sqrt(p) theorem.

The effective all-base logarithmic bound and the square sieve do not need a large prime factor. This bound instead uses that a large prime cannot be spent in either near-edge even offset; the trace forces it into an odd coordinate where the quantized polynomial makes it detectable. None of these assertions is a claim about consecutive primes.
