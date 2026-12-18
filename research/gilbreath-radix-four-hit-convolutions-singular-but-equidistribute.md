# Earliest-hit Cantor convolutions stay singular but approach uniformity at an exact rate

The [radix-four address identity](https://github.com/eliottcassidy2000/math/blob/916e9d7dbffdee411c0395f58d217d02e9afad81/research/heraclitus-gilbreath-earliest-gray-fiber-radix-four-carries.md) identifies the normalized earliest-hit addresses, after affine recoding, with the law μ of X=∑_(j≥1) B_j/4^j for independent fair bits B_j. Write ν_k for the sum of k independent such variables modulo 1. This complements finite additive energies: for every finite k, ν_k is singular continuous, but its interval discrepancy from Haar is exactly of order ρ^k, where
```
ρ = ∏_(j≥1) cos(π/4^j) = 0.692628912699… .
```
For k≥3 even the *real*, unwrapped sum has full interval support [0,k/3].

## Singularity despite interval support

The sum has independent digit vectors, and multiplication by four modulo one discards the first vector (its sum is an integer). Hence ν_k is invariant and ergodic for multiplication by four, as a factor of the Bernoulli shift. Haar is another ergodic invariant law. The two measures are distinct: the first Fourier coefficient of ν_k has modulus ρ^k>0. By the ergodic theorem, the time average of the first circle character converges to distinct constants on sets of full measure for the two laws, so they are mutually singular. The unwrapped measure is singular too: inverse images of a Haar-null set under reduction mod 1 are countable unions of translates of a null set. Nonatomicity follows by conditioning on all but one of the independent summands, since X has no atoms.

In the real sum, each digit can take every value 0,…,k. On [0,k/3] the first-step subintervals [d/4,d/4+k/12] overlap or touch for k≥3 and cover the full interval. The nested digit construction therefore gives the asserted support. Thus interval support, atomlessness, and a density are three different issues, as in the [residual sieve's singular law](https://github.com/eliottcassidy2000/math/blob/0d29063585de83bd29ca1849a2b4c4487c98ca32/research/heraclitus-narcissistic-residual-covariance-singular-law-and-edge-tail.md), but the mechanisms are separate: an ergodic non-Haar factor here, sparse prime choices there.

## Uniform Fourier gap off a single lacunary family

For integer n, the modulus of the Fourier coefficient of μ is ∏_(j≥1)|cos(πn/4^j)|. Multiplying n by 4 does not change it. Strip powers of four; if the residual n is 2 mod 4, the coefficient vanishes. If n is odd, at every j its distance from the nearest multiple of 4^j is at least 1, so each factor is at most cos(π/4^j). The products reach ρ at n=±4^s.

For odd n≠±1, let j≥2 be the first level at which n is neither 1 nor −1 modulo 4^j. Its distance from zero modulo 4^j is at least 4^(j−1)−1 because the preceding residue was ±1. At this level the normalized distance is at least 3/16. Comparing just this factor yields a uniform savings κ=cos(3π/16)/cos(π/16)<1. Thus every nonzero frequency outside {±4^s} has coefficient at most κρ in modulus.

Apply the [Erdős–Turán inequality](https://combinatorica.hu/~p_erdos/1948-02.pdf#page=1) in its interval-discrepancy form to ν_k, whose coefficients are the k-th powers of μ's. The harmonic weights on the positive frequencies 4^s have sum 4/3. The remaining sum through L is O((κρ)^k log L). Taking L=ceil(ρ^(−k)) yields an O(ρ^k) upper bound, since kκ^k is bounded. Conversely integration by parts against the cumulative discrepancy on [0,1) gives |ν̂_k(1)|≤2π times its maximum absolute discrepancy. This proves the two-sided rate without a superfluous factor k.

The estimate is for the limiting address model, not a statement about primes or about the earliest-hit distribution at odd order. The equality of finite four-sums records when carries first affect finite energy; the nonvanishing lacunary coefficients show why even arbitrarily many independent addresses never acquire a density at any finite convolution order.