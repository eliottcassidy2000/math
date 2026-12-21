# A thin quota ridge changes the Pell Gumbel correction

The [resolved Pell coupling](https://github.com/eliottcassidy2000/math/blob/3c474d9a4ab2b551d05a458ac851dc750cafe05e/research/erdos367-marked-pell-wing-independent-clocks-extreme-coupon-cutoff.md) and [Weil's uniform logarithmic quota law](https://github.com/eliottcassidy2000/math/blob/69575f0c9093f5558806e26beadb4445cb6c59e3/research/weil-erdos367-pell-wing-logarithmic-quota-cutoff.md) give independent Poisson counts in joint total variation over the logarithmic horizon, when the arithmetic ratio varies over the specified compact interval. A heterogeneous quota with a thin band of hardest labels changes the log-log coefficient and localizes the remaining labels.

Let m→∞ be a uniformly resolved collection of named labels, L=log m, and n=floor(αL), where α>0. For a fixed ν>0, give labels i=1,…,m the quota
```
 k_i = 1 + max(0, n − floor(L(i/m)^ν)).
```
Write s_m>1 for the solution of n(s_m−1−log s_m)=L, let r_m=1/s_m→r∈(0,1), and let η_m=1−r_m. Define
```
 C_ν(r)= Σ_(d≥0) r^d [(d+1)^(1/ν)−d^(1/ν)]
 μ_m(u) = n s_m +
  [−(log(2πn))/2 − (log L)/ν + log(C_ν(r_m)/(1−r_m)) + u] / η_m .
```

At physical tick floor(4H μ_m(u)), the probability that every label has filled its quota tends to exp(−exp(−u)). For a quadratic ridge ν=2 the usual negative log-log coefficient **doubles**, from −1/(2η) to −1/η. For a linear ridge it triples. Keeping the exact n avoids an untracked order-one rounding drift.

The locations of labels still behind, at scaled locations z=i L^(1/ν)/m, converge to a Poisson process on [0,∞) with intensity
```
 exp(−u) · r^floor(z^ν) dz / C_ν(r).
```
Conditional on appearing there, the shortfall beyond its own quota-minus-one has independent probabilities (1−r)r^j, j≥0. These are drifting labels near a shrinking ridge, not a uniform cloud over the original label list.

## Proof

Work first with the independent Poisson(μ) count vector, transferred at the end by the pinned joint total variation bound. For p₀=P(Poisson(μ)≤n) and μ=ns_m+y with y=O(log L), the pinned Stirling computation gives
```
 m p₀ = (1+o(1)) exp(−η_m y)/[(1−r_m)√(2πn)].
```
For each fixed nonnegative integer d, the below-quota probability with threshold n−d, divided by p₀, tends to r^d. This follows by summing the consecutive Poisson mass ratios from n downward, with geometric domination. In fact the ratio for any 0≤d≤n is ≤(n/μ)^d: pair each mass at v≤n−d with the mass at v+d and use the ratio of falling factorials to μ^d. The clipped region d>n contributes at most m p₀ (n/μ)^n, negligible on this scale.

At z=i L^(1/ν)/m the quota depression is floor(z^ν). The mesh is L^(1/ν)/m. On bounded z intervals the fixed-d ratio and Riemann sums give the intensity against r^floor(z^ν). The preceding geometric bound controls the whole tail by an integrable envelope exp(−c z^ν); grid sums of this monotone envelope are uniformly bounded and have vanishing far tail. The integral of r^floor(z^ν) is C_ν(r), so the total expected number underfilled is (1+o(1))m p₀ L^(−1/ν) C_ν(r). The displayed centering makes it tend to exp(−u). The largest individual underfill probability tends to zero; product generating functions yield the cover probability and the independent Poisson counts on disjoint location intervals. For the deficit mark, the ratio of a mass j below n−d to the mass at n−d tends to r^j for fixed d and j, with the same uniform geometric tail bound. This proves the marked assertion. Since μ_m(u)=O(log m), the existing joint coupling transfers the results as written.

The additional −(log L)/ν comes from the number of labels near the quota peak, not a change in single-label interval width. This is a new limit in the marked varying-ratio Pell model, not a result for a fixed arithmetic ratio or for the unrestricted Erdős #367 problem.
