# A universal independent Pareto overshoot for powerful-window covers

The [single-window overshoot](https://github.com/eliottcassidy2000/math/blob/0935ac20c2e3c8d7d7bfbffaef56184ea7211e4e/research/erdos367-935-prime-truncated-dickman-simplex.md) extends to arbitrary overlapping windows and mixed valuation layers. Let B_i be the marked parts, let the event be A log B ≥ a log T with all a_j>0, and let τ be the minimum cover cost. Define the common multiplicative overshoot by
```
R_T = min_j [ exp((A log B)_j/a_j) / T ].
```
Conditioned on the event, R_T converges to a **Pareto law of index τ**. Moreover its limit is independent of the macroscopic face position, the discrete inactive marks, and the direction of the active normal fluctuation after subtracting the common overshoot. This holds in the untruncated model and under a fixed-power prime cap; only the tangential face density changes in the latter.

## Radial decomposition of the normal cone

Use F,V,E,I,J,w from the [joint normal and inactive limit](https://github.com/eliottcassidy2000/math/blob/dfd3becff7671266c94ce988f52083ee4b61f779/research/erdos-powerful-cover-forced-zero-limit-mark-sampler.md). Fix u⁰ in relint F and put w₀=pr_(V^⊥)u⁰_J. Since the E rows vanish on V, A_(E,J)w₀=a_E; also c_J·w₀=τ. In the normal law define
```
r(w,m) = min_(j∈E) ((A_(E,J)w + A_(E,I) log m)_j / a_j),
w* = w − r(w,m) w₀.
```
The r≥0 domain is precisely the translated cone of the boundary law. Translation by h w₀ for h≥0 maps that domain bijectively onto its r≥h subset. It shifts r by h, keeps w* and m unchanged, and multiplies the normal density by exp(−τh). Hence for every measurable set D of (m,w*), the limit factors as
```
Pr(r≥h, (m,w*)∈D) = exp(−τh) Pr((m,w*)∈D).
```
This proves independence without a choice of surface normalization on the possible facets of the boundary. Exponentiating r gives the Pareto variable.

On compact pieces of relint F the nonpersistent rows have gaps proportional to log T, so they cannot affect the minimum in R_T once the normal fluctuations and the inactive marks are bounded. Their complement is controlled by the original face-tail domination. Thus the finite observable converges to the described r. The [Dickman tilt under prime truncation](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md) depends only on the tangential point. Inserting tests of r,m,w* into that proof leaves the normal integral untouched, so its tilted version has the same independence. Likewise the [relative largest-prime variables](https://github.com/eliottcassidy2000/math/blob/bc32f0c4266497372976043007fa1315eb1c8bee/research/erdos-powerful-cover-largest-prime-joint-limit.md) can be retained without changing the overshoot law.

The Pareto index is the total cover cost, not the number of tight windows, and simultaneous overshooting does not require independent window excesses. This is a natural-density statement, not a pointwise upper bound.