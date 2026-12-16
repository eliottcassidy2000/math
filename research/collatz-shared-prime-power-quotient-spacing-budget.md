# Repeated table quotients obey a layer-by-layer spacing budget

Let m₀ be the initial odd table label and d_t=gcd(m₀,m_t) on either full-step Collatz rail. The [two-horizon carry bound](https://github.com/eliottcassidy2000/math/blob/cf52d7084924cf0f1baa2c434998c650a6c0b669/research/collatz-multiple-large-quotients-same-seed-height-fence.md) gives gcd(d_i,d_j)≤(11/4)·2^(j−i). The same carry argument can price all visits in a window without assuming that the shared factors at different visits are independent.

For a prime-power layer p^a|m₀ define its spacing
```
g(p^a) = max(1, ceil(log₂(4p^a/11))).
```
If that layer is read at two times, their gap is at least g(p^a): p^a divides the intervening carry and hence cannot exceed its bound. Consequently in any window of T consecutive time indices, at most 1+floor((T−1)/g(p^a)) indices read it. Sum the logs by layers to get
```
Σ_t log₂ d_t ≤ Σ_(p^a | m₀) log₂ p · [1 + floor((T−1)/g(p^a))].
```
Both sums refer to that same fixed initial label and same time window. In particular the number of times d_t≥D>1 is bounded by the right-hand side divided by log₂ D. The budget is uniform in where the window begins.

A coarser but useful corollary: if all prime factors of m₀ are at least P≥3 and a quotient threshold costs a fraction η of its log size (D=m₀^η), the number of threshold hits is at most η^(-1)[1+floor((T−1)/g(P))]. This covers moderately large, occasional marks, not just near-maximal quotients at prescribed horizons. For prime-power initial marks one can strengthen it further: if m₀=p^b, demanding d_t≥p^a is exactly reading layer a, so the factor η^(-1) can be dropped.

No implication that a divergent orbit needs recurring large marks is used. Short returns here are returns of specified factor layers, not necessarily returns of the height.
