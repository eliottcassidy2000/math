# The missed Artin log mass has a beta limit, not a constant

Start with the [marked delay law](https://github.com/eliottcassidy2000/abstract-structures/commit/dd4b44813dd98cbe96db03379304d791eff16db5) and its [conditional all-scale cutoff asymptotic](https://github.com/eliottcassidy2000/math/commit/fe0cda224d333bc5d236af9dc2185c8b7bdc8f12). Use exactly their order of limits: first the original wheel cutoff k tends to infinity at fixed log-size θ under Hooley's splitting-field GRH hypothesis, then θ tends to infinity. These are admissible offsets, not prime-occurrence statistics.

Let S_θ be the fraction of the total log scale carried by Artin prime factors *above* the cutoff (multiplicity included). In the marked fixed-θ model set x_i=log(p_i)/(θ log k), so S_θ=sum x_i lies in [0,1]. Then
```
S_θ  ⇒  Beta(δ,1−δ)
```
as θ→∞, where δ is the Artin density. In particular its mean tends to δ but its variance tends to δ(1−δ)/2, strictly positive. A deterministic mean log-mass replacement therefore loses information even in this iterated model.

## All moments by marking blocks instead of just one factor

For a fixed number j of ordered distinct marked factors, with positive integer exponents m_1,...,m_j, the marked simplex gives
```
E sum_distinct x_1^m_1 ... x_j^m_j
 = δ^j ∫_{x_i≥1/θ, Σx_i≤1} (∏x_i^(m_i−1))
        B(θ(1−Σx_i))/B(θ) dx.
```
This follows by choosing the j marked factors and absorbing the remaining unmarked factors in B. Each marking cancels one position in the factorial normalizer. The cited coefficient B tends to a positive finite limit, is bounded away from its origin, and is O(s^(−δ)) as s tends to zero. For θ≥1 the ratio in the integrand is eventually bounded by a constant times 1+(1−Σx_i)^(−δ). Because δ<1 and the m_i are positive, this is integrable on the simplex; the limit of the ratio is one in its interior. Repeated elementary beta integrals then give the limiting intensity moment
```
δ^j ∏(m_i−1)! / (m_1+...+m_j)!.
```

Expand S_θ^m by taking a partition of the m marked positions into those using the same prime-factor index. For each block of size d, the intensity gives a factor (d−1)! and one factor δ. The factor (d−1)! is exactly the number of cyclic orders on that block. Summing over partitions is thus the cycle enumerator of permutations on m symbols, weighted by δ per cycle. It is δ(δ+1)…(δ+m−1): add the newest symbol either as a singleton with weight δ, or in any of the existing cycle gaps. Consequently
```
lim E S_θ^m = δ(δ+1)...(δ+m−1)/m!.
```
These are the moments of Beta(δ,1−δ), by the beta integral. Compact support on [0,1] makes them determine weak convergence. This derivation does not assume any general Poisson–Dirichlet result.

The result concerns the iterated limit only; the domination used above does not justify a growing θ(k) in the original sieve or transport of a prime reset to the fixed wall.
