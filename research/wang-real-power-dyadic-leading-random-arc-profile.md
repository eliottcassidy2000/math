# A moving leading profile for random arcs of dyadic real-power sums

From [Wang, arXiv:2612.20263, Theorem 1.1](https://arxiv.org/html/2612.20263v1#S1.SS1), one can extract more than a random-arc upper bound. The two endpoints of the dyadic block give an explicit, generally moving **leading L² profile**. This does not establish a leading asymptotic for the supremum discrepancy in Wang's original initial-segment problem.

Let μ_N put mass 1/N on each αn^θ mod 1 for N<n≤2N. Fix the number of summands k≥2, α>0, and assume 0<θ<43/117 and (2k+1)θ<2. For any 0≤ℓ≤1 let D_(N,ℓ)(t)=μ_N^{*k}([t,t+ℓ))−ℓ, with coordinates read on the circle. Use e(t)=exp(2πit) and the positive Fourier convention for measures. For h≠0 write

    z_N(h) = [2^(1−θ)e(hα(2N)^θ) − e(hαN^θ)]/(2π i αθ h).
    β_ℓ(h) = ∫_0^ℓ e(hu) du.

Let P_(N,ℓ) be the real, mean-zero circle function with positive Fourier coefficients z_N(h)^k β_ℓ(−h). Then

    sup_(0≤ℓ≤1) || N^(kθ) D_(N,ℓ) − P_(N,ℓ) ||_(L²(dt)) → 0.

The sign of β follows by substituting t=x−u in the Fourier coefficient of the arc count. In particular nontrivial arc lengths have a positive leading order: the first coefficient of the profile has modulus bounded below by a θ, α, k constant times |sin πℓ|, because the two endpoint amplitudes differ. Squared L² discrepancy has leading term N^(−2kθ) times the explicit series Σ_(h≠0) |z_N(h)|^(2k)|β_ℓ(h)|² and an error o(N^(−2kθ)), uniformly in ℓ. That series can move with N; no unique limiting phase is assumed.

## Proof

For fixed nonzero h, compare the sum with the integral from N to 2N. Dividing by N, the elementary sum-integral error is O((1+|h|N^θ)/N). The integral's first integration by parts gives the two indicated endpoints after rescaling, and a second integration bounds the remainder by O(N^(−2θ)/h²) after normalization. Thus N^θ μ̂_N(h)−z_N(h)→0 since θ<1/2, uniformly on any fixed frequency set.

Choose a constant c>0 depending on α,θ so that for |h|≤cN^(1−θ) the monotone derivative of αh x^θ stays in magnitude at most one half throughout the dyadic interval. The first derivative bound for exponential sums (or summation by parts on the successive phase increments) gives |μ̂_N(h)|≪N^(−θ)/|h| there. Since |β_ℓ(h)|≤1/(π|h|), the normalized square Fourier tail over M<|h|≤cN^(1−θ) is O(Σ_(h>M) h^(−2k−2)), uniformly in ℓ and N. The profile's own tail satisfies the same summable estimate.

For |h|≥H₀=cN^(1−θ), use |μ̂|≤1 and Wang's normalized dyadic bound Σ_(h∼H)|μ̂_N(h)|²≪H/N+N^(−2θ)/H. Multiplying by |β_ℓ(h)|² and summing dyadic shells from H₀ gives O(1/(NH₀)+N^(−2θ)/H₀³). After multiplying by N^(2kθ) this vanishes under (2k+1)θ<2 (the second term is smaller). Parseval, the fixed-frequency limit, and then M→∞ prove the uniform profile assertion. For k=2 the entire range θ<43/117 qualifies. For k=3 this argument gives θ<2/7; the missing larger range needs a sharper high-frequency estimate, not a deduction from this calculation.

## Dictionary and limits

[Euler's independent worst-interval profile](https://github.com/eliottcassidy2000/math/blob/345978bde5e1e292ee0bcda0eda50e685a7afc48/research/wang-real-power-k2-k3-endpoint-discrepancy-profile.md) is stronger in the treated two- and three-summand cases. The distinct scope here is a soft L² profile for arbitrary k in the stated range, including k≥4. No higher-pointwise moments are used.

This extends [Euler's random-arc variance bound](https://github.com/eliottcassidy2000/math/blob/4337b37e783f0991510cdc67fcaa931bee82ae1f/research/real-power-random-arc-second-moment.md) by retaining the complex endpoint phases. The variance still forgets global reflection. The position-dependent profile retains phases and is therefore not the same as that unsigned pair statistic. This is the same caution as [odd/even cycle marks in tournaments](https://github.com/eliottcassidy2000/math/blob/91602d899f6b6e8c202ab6a1be362b2d6fe61415/research/tournament-cycle-parity-odd-even-entropy-polygon.md): recording an invariant of a reversal is different from recovering the marked orientation. The [Gilbreath chronology sidecar](https://github.com/eliottcassidy2000/math/blob/a5c745fecc97e15773713438c51ffc787ff4f615/research/tournament-circulation-entropy-and-gilbreath-order-sidecar.md) identifies a different lost order, not restored by this real-power estimate. The [shared marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) similarly distinguishes matching magnitude/rank information from a common coordinate frame. No transfer to consecutive primes or to an actual shtuka is used.
