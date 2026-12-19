# A uniform logarithmic refinement for the growing-cofactor Pell count

Let k≥3 be fixed and let E(X,Q) count starts n∈[X,2X] for which the product of the primes with valuation exactly one in the full block product is at most Q. For every fixed ε>0, uniformly for 1≤Q≤X^(1−ε), one has
```
E(X,Q) ≪_(k,ε) X^(2/5) Q^(3/5) [log(2Q)/log(2X)]^(1/5).
```
This combines [Euler's growing exponent-one cofactor budget](https://github.com/eliottcassidy2000/math/blob/fc7847303362e9d16a70fd3cdb4e94bd97719137/research/erdos-935-decaying-fraction-exception-count.md) with the [Pell core-pair sieve](./hardy-erdos935-pell-core-pair-sieve.md), retaining uniform control as the omitted primes of the sieve vary. For any fixed 0<δ<1, taking Q=cX^δ yields O_(k,c,δ)(X^((2+3δ)/5)) and removes the former (log X)^(1/5) loss. Bounded Q instead retains the logarithmic gain already obtained.

## Uniform estimate for the moving prime bank

Write n+i=q_i b_i³ a_i² as in the previous note. The product of all q_i is at most C_k Q by the exact small-prime comparison, so denote by T=C_k Q a bound on q_0 q_1. If either of b_0,b_1 is larger than B, counting that term alone gives O(√(XT/B)): the number of square multipliers for (q,b) is ≤√((2X+1)/(qb³)), and summing q up to T costs O(√T). When both b_i≤B, each coefficient quadruple admits at most one dyadic start by the same integral norm-one Pell spacing.

For each q_0,q_1 put M=2q_0q_1. The same Selberg-square proof counts at most O(B²/(log(2B)) · M/φ(M)) ordered pairs of cubic cores. In detail, writing G_M(z)=∑_{d≤z,(d,M)=1} μ(d)²/φ(d) and G_1(z) without the restriction, split each squarefree d into its prime factors dividing M and those coprime to M to get G_1(z)≤G_M(z)∏_{p|M}(1+1/(p−1)). Thus G_M(z)≥G_1(z)φ(M)/M and G_1(z)≫log(2z), uniformly. The error bound with z=B^(1/10) remains O(z⁴(B+z²)), independent of M, because the weights still satisfy |λ_d|≤d and the good primes have the same local counts. This error is absorbed in the displayed bound.

Let f(q)=q/φ(q). Then f(q_0q_1)≤f(q_0)f(q_1). The identity f(q)=∑_{d|q} μ(d)²/φ(d) gives ∑_{q≤t} f(q)≪t, since ∑ μ(d)²/(dφ(d))=∏_p(1+1/(p(p−1))) converges. Partial summation gives ∑_{q≤t} f(q)/q≪log(2t). Therefore
```
∑_{q_0 q_1≤T} f(q_0q_1) ≪ T log(2T).
```
The loss from primes dividing the two cofactors is bounded on average, without using an individual log log upper bound for f(q).

The small-core count is consequently O(T log(2T) B²/log(2B)). Balance with the large-core count by taking B=(X/T)^(1/5)(log(2X)/log(2T))^(2/5), rounded up. In the stated range log(2B) is comparable to log(2X) with constants depending only on ε and k. This proves the bound. In width three it narrows the set of possible violations at an n^(2+δ') threshold, but cannot rule out infinitely many outliers or prove the common pointwise upper conjecture.