# Consecutive powerful windows: one carry per prime for the summed overlap

The [adjacent-window Gaussian covariance](./erdos-powerful-conversion-adjacent-windows-negative-gaussian-covariance.md) is the two-window case of a telescoping law. Combine it with [the single-window higher-full large deviations](./gauss-erdos-higher-full-conversion-large-deviations.md).

Fix m and r. Sum the log conversion ratios of the m consecutive disjoint width-k blocks beginning at n,n+k,…,n+(m−1)k, and center by m times the exact single-block residue mean. The normalized sum divided by k has a large-deviation principle at speed k/log k with cumulant
```
Λ_(m,r)(t) = ∫₀¹ [log(1−a(x)+a(x)e^(t w_r(x))) − t w_r(x) a(x)] dx,
a(x)={m/x},
w_r(x)=1 for x<1/r, r between 1/r and 1/(r−1), and 0 above that.
```
The same empirical range k≤(1−ε)log H holds on physical windows of H possible starts. At the Gaussian scale its limiting variance after division by k log k is ∫ w_r(x)^2 a(x)(1−a(x))dx. In particular in the iterated limit k→∞ then m→∞, that variance tends to (1/6)(1/r+r²/(r(r−1))), which is 5/12 for r=2, not something growing linearly in m. This is a statement about overlap; it does not bound the individual powerful parts.

Proof of the carry: at a prime p, ignore p² hits first. Each block has M_j=floor(k/p)+B_j multiples. After centering, the contribution equals w_r(p/k)(B_j−E B_j). The total number of hits in all m blocks is simply the number in one interval of length mk. Thus ∑B_j equals floor(m{k/p}) plus one Bernoulli of mean {mk/p}. This is a distribution of an actual common residue, not an independence assumption across adjacent windows. The cumulant now follows by the same prime Riemann sums for fixed m; the Gaussian follows by Lindeberg with bounded centered per-prime contribution for fixed m. In the true model, at p≥ε₀k the discarded correction occurs only at one of mk possible square-hit offsets, instead of k; with fixed m this just changes constants in the exponential-equivalence argument. Small p are still discarded deterministically at cost O_(m,r)(ε₀k) because per-block *centered* exponents are bounded. The prime-only CRT period and its interval error are unchanged.

For the final variance limit, split the integral at the two jump points and substitute u=1/x. For periodic g(y)={y}(1−{y}), ∫ g(mu) f(u)du→(1/6)∫ f for any integrable f, by partition into periods first for step functions then by L¹ approximation. Take the integrable piecewise weight f(u)=w_r(1/u)²/u². This gives the explicit constant without replacing the common prime marks by independent windows. The iteration order matters; this proof does not assert a simultaneous unbounded m result.

The archive mechanisms are residue transport without resampling, carry telescoping across Young-boundary slices, and toggling a named marked phase rather than fitting a spectral tail from aggregate counts.