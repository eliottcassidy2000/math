# Exact sliding-window noise for the symmetric Markov residue proxy

A finite prime census should not be compared only to the expectation under a proxy. Adjacent windows overlap. Here is the exact variance for the dyadic half-block character in the symmetric Markov residue model, before splitting by endpoint product.

Let S_i be a stationary fair sign chain with independent innovations E_i=S_i S_(i+1) of mean ρ. For the product of 2m consecutive residue signs starting at i, write

    Z_i=S_i···S_(i+2m−1)=∏_(j=0)^(m−1) E_(i+2j).

Then E Z_i=ρ^m. At odd lags the innovation sets are disjoint, so the covariance vanishes exactly even though the residue intervals overlap. At lag 2h for 0≤h<m the sets have overlap m−h; cancel the shared signs to get

    Cov(Z_i,Z_(i+2h))=ρ^(2h)−ρ^(2m).

All greater lags have covariance zero. For N consecutive starts the exact sampling variance is therefore

    Var(Σ_i Z_i) =
      N(1−ρ^(2m))
      + 2 Σ_(h=1)^min(m−1,floor((N−1)/2))
          (N−2h)(ρ^(2h)−ρ^(2m)).

In particular when m,N both grow and |ρ|<1 is fixed, the variance per start tends to (1+ρ²)/(1−ρ²). This follows by dominated convergence; the terms are bounded by ρ^(2h). The two interlaced substreams of windows are actually independent, not just uncorrelated: one uses even-indexed innovations, the other odd-indexed innovations. Window overlap therefore changes the noise by a finite factor here, not by the full window width.

[Gauss's conditional mean benchmark](https://github.com/eliottcassidy2000/math/blob/81991875aa06d286bb49e0be94d6a59764e94d74/research/gauss-gilbreath-markov-parity-terminal-pools.md#if-the-residue-signs-rather-than-the-gap-signs-are-markov) uses these even-length products. The variance above is for the pooled raw even-lag sum, not the self-normalized endpoint-slice statistic or odd-length outer sums. It is exact for the proxy and is not a p-value for prime data without additional assumptions.
