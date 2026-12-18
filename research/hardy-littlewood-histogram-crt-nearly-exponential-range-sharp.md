# The nearly exponential fixed-histogram CRT range is sharp in scale

The [sparse-carry upper theorem](https://github.com/eliottcassidy2000/math/blob/473d07102eaf52975099ed841c25b0b61bd23653/research/hardy-littlewood-histogram-crt-nearly-exponential-moduli.md) obtains relative equidistribution for log m up to a small constant times k/log k. The construction below shows that the scale k/log k cannot be increased uniformly, even with no suffix and with both required digit counts of linear size.

Fix b≥2. For each large integer ℓ put m=b^ℓ−1, g=b−1, n=m/g, t=floor(c log ℓ), and k=tℓ, with a sufficiently small positive fixed c. Use a histogram with exactly floor(k/4) digits 1 and the rest 0. Write μ for the law of N, identify its deterministic coset mod g with Z/n, and let U be uniform on that coset. Then as ℓ→∞,
```
χ²(μ||U) = n Σ_a (μ(a)−1/n)² → ∞.
```
In particular a uniform relative-error estimate fails at log m comparable to k/log k with a sufficiently large multiplicative constant. This is not a lower bound on ordinary total variation.

## A full orbit of slow characters

The characters e(b^j N/m), j=0,...,ℓ−1, give ℓ distinct nontrivial effective modes: b has order ℓ modulo n, since n>b^(ℓ−1) and no smaller positive b^d−1 can be divisible by n. Adding a constant phase when identifying the coset does not change a magnitude. Block cyclicity b^ℓ=1 mod m and uniform permutations show that all ℓ magnitudes are identical.

For j=0 keep the last M exponent positions of each ℓ-cycle, with M=ceil(4 log_b ℓ). The other phases have total unsigned size O_b(t b^(−M)), so dropping them alters the Fourier expectation by at most that much (up to a factor 2π). The kept tM labels of the exact histogram are draws without replacement from a population with fraction ρ=floor(k/4)/k of ones. Couple to independent draws from that population with replacement: conditioned on distinct sampled indices, they agree with the desired law. The coupling error for a unit-modulus statistic is O((tM)^2/k)=O_b(log³ℓ/ℓ).

For independent draws, with angles 2πb^i/m, the factor at a digit is 1−ρ+ρ e(b^i/m). Because ρ≤1/4 its modulus is at least 1/2, and
```
−log |1−ρ+ρ e(x)| ≤ C ||x||²
```
with an absolute C (square the modulus and use log on [1/4,1]). The sum of squared arguments b^i/m for a single cycle is bounded by a constant depending only on b; keeping fewer arguments only helps this upper bound. Hence the product modulus over all kept digits is at least exp(−C_b t). Take c so small that 2C_b c<1, with room to spare. The two approximation errors are o(exp(−C_b t)), giving a lower bound (1/2)exp(−C_b t) for the true Fourier magnitude of every orbit member.

Parseval now gives χ²≥(ℓ/4)exp(−2C_b t)→∞. Since log m∼ℓ log b and k∼cℓ log ℓ, these are moduli of the claimed order. The lower bound uses only a resonant digit permutation family; it says nothing about prime-weighted averages or whether different histogram assumptions can enlarge the range.
