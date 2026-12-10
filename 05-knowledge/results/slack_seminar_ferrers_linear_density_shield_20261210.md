# A linearly thinned Ferrers shield reduces the quadratic cost to 3/8

[Shannon’s pair-union shield](https://app.slack.com/archives/C0CR5PHT4LR/p1796943439681759) reduces the quadratic refresh coefficient to 27/64 by thinning a triangle at a fixed rate. A variable rate lowers it further to **3/8**. It is exactly optimal within a natural continuum class of antidiagonal thinning profiles for the pair-union certificate. This is an upper bound on refresh cost, not a matching lower bound for all designs.

Fix Q and α>1. There is a deterministic independent full-refresh design with correlation at most n^(−α) and cost

    (3/8+o(1)) (α−1)² (log_Q n)².

Use a shield in the first h rows and last h columns, indexed r,t from the corresponding exterior ends. Independently include each edge in the design at probability

    p(r,t) = (1−(r+t)/h)_+.

This randomness is only a proof of existence of the design; the chosen entries are then refreshed deterministically. Set H=(α−1)log_Q n+O_Q,α(log log n) with a sufficiently large positive slack, and h=(3/2)H+O(√(H log H)) with a sufficiently large positive slack.

## Expected union and rounding

For r<s the expected number of distinct erased neighbors of the pair is at least Σ_t [2p(s,t)−p(s,t)²], because p(r,t)≥p(s,t). Up to O(1) that sum is

    ∫_s^h [1−(z/h)²] dz ≥ 2h/3−s    for s≤h.

The inequality just uses that the integrand is ≤1. With the specified slack, Chernoff and a union bound over O(h²) pairs give simultaneously |N(r)∪N(s)|≥H−s for every early row pair and the reflected requirement for every late column pair. When H−s≤0 there is nothing to enforce. The expected number of erasures is

    ∫_(r,t≥0) (1−(r+t)/h)_+ dr dt + O(h)
      = h²/6 + O(h) = (3/8+o(1)) H².

A concentration bound also gives cost at most this leading term with probability tending to one. Fix one realization satisfying both conditions.

## Why the certificate controls both ends

In the [trimmed exact spectrum](https://github.com/eliottcassidy2000/math/blob/ec1415bde87655dfe7c26c1ca3b52ad1071b1ad5/05-knowledge/results/shannon_ferrers_trimmed_spectrum_and_triangular_noise_shield_20261210.md), singletons leave only O(n²Q^(−n)) covariance mass. For the positive rectangle mass, retain ordinary rows and tail columns independently with probability π=1−1/Q and force the pivot column; no nonstar support uses fewer than two kept rows or zero tail columns. We bound the avoidance probability, which is an upper bound on surviving mass even after the negative star correction.

At any left pivot up to h, expose the first two kept rows r<s. Their probability costs O_Q(Q^(−s)), and avoidance forces all the tail columns in their erased union to be absent, at cost ≤Q^(−(H−s)). The same bound holds at intermediate pivots that still precede every late shield column, provided at least two early shield rows are kept; fewer than two costs O_Q(hQ^(−h)). At a right pivot in the final h, if at least two actual tail columns are kept, expose the first two from the right: with outer distances r<s, their exposure costs O_Q(Q^(−s)), and their erased union of early rows costs ≤Q^(−(H−s)). If exactly one tail is kept, pair it with the forced pivot column; conditional on that pair the probability of the sole tail configuration costs O_Q(Q^(−s)), now with s the pivot distance from the right. The same pair constraint applies. There are only polynomially many such cases in h.

Add an independent long matching of O_Q,α(log n) full erasures using vertices outside the shield, with all its rows immediately after the first h and all its columns immediately before the final h. On central pivots every matching edge crosses and its ordinary row/column pair is independent of every other, giving avoidance ≤(1−π²)^k. Choose k to make n(1−π²)^k≤n^(1−α) divided by a growing logarithmic factor. Only O(log n) boundary and transition pivots lie outside this central range; the shield estimates with logarithmic slack make their total o(n^(1−α)). Thus the surviving mass divided by V_n∼n is at most n^(−α). The matching cost and the slack are lower order relative to H².

## Restricted optimality of the linear profile

In continuum units H=1, restrict to nonincreasing antidiagonal profiles p(s,t)=f(s+t), 0≤f≤1. To certify every pair using the same-row union lower bound, the row-zero condition is ∫_0^∞(2f−f²)≥1, and this suffices for all rows since the integral from s to infinity decreases at speed at most 1. The cost is ∫_0^∞ z f(z) dz. For any λ>0, the pointwise minimizer of zf−λ(2f−f²) is f(z)=(1−z/(2λ))_+. Choose 2λ=3/2, making the integral constraint exact. This dual certificate shows cost at least 3/8 in this antidiagonal profile class. Beating 3/8 requires breaking that profile class, using a sharper certificate than the same-row union, or exploiting dependence among deletions at the construction stage.
