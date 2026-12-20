# The three raw Gilbreath lags are not jointly uncorrelated

[Hardy's exact marginal variances](https://github.com/eliottcassidy2000/math/blob/1ab34d5bfbdfebcf93de58d39b2fc0e48546a978/research/hardy-gilbreath-three-lag-exact-markov-variance.md) calibrate the three raw lag sums in the stationary symmetric Markov proxy. The two odd lags have a nonzero cross-covariance, with the sign of the innovation correlation ρ in the large-window limit. Either cross-covariance with an even lag is exactly zero by global sign flip. No central limit claim or statistical law for primes is used.

Let n be even, a=n−1, with odd-lag products U_j on sites j+1,…,j+n−1 and V_j on sites j,…,j+n. Define their raw sums on N consecutive starts. For integer h, the overlap kernel is

    E[U_j V_(j+h)] = ρ^e,
    e = |h|                       if |h| is odd or |h|≥n;
        n                         otherwise.

Both means are zero. To verify the kernel, compare the shorter interval [0,a−1] with the longer [t,t+a+1], where t=h−1. Symmetry under reflection sends t to −t−2, so take h≥0. At h=0 the two surviving sites are distance n apart. For 1≤h<n, the symmetric difference has two runs of h−1 and h+1 signs; if these lengths are even, pairing within each run uses h edges. If they are odd the central seam adds the missing distance and the total is n. For h≥n the intervals are disjoint and each has odd cardinality, and pairing across the intervening gap gives h edges. Disjoint innovation intervals then give the power of ρ.

In particular the exact covariance of the two sums is

    N ρ^n + 2 Σ_(h=1..N−1) (N−h) ρ^e(h).

For n,N→∞ at any fixed |ρ|<1, the covariance per start tends to 2ρ/(1−ρ²). The marginal variances per start tend to (1+ρ²)/(1−ρ²), by Hardy's formula. Thus the sum and difference of the odd-lag totals have limiting variances per start 2(1+ρ)/(1−ρ) and 2(1−ρ)/(1+ρ), respectively. This distinguishes the two endpoint combinations in the [three-lag readout](https://github.com/eliottcassidy2000/abstract-structures/blob/aef354228f3c150fea25e8ffbe02a0e8216f9605/concepts/exact-vs-noisy-traces/gilbreath-endpoint-conditioned-three-lag-test-and-parity-cycle.md).

For Hardy's N=1,333,570, n=524,288 and fitted symmetric proxy ρ≈−0.120379, the odd-lag correlation is about −0.2373. Their observed sum −2,524 is −1.74 proxy SDs and their observed difference 1,356 is +0.74 proxy SDs. These are standardized comparisons within the proxy, not significance statements about prime data or about the conditional slice ratios.
