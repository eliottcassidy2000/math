# The critical uniform Pell bank needs an unbounded logarithmic correction on a subsequence

At tube power κ=1/2, the [shortened uniform-bank bound](https://github.com/eliottcassidy2000/math/blob/6b0ce6bf206bb34bbbc09aa56cd5fc64f42fb453/research/gauss-erdos367-uniform-bank-critical-wing-oscillatory-bound.md) is O(h^(3/2)M^(-1) log M) beyond the Gamma scale. The logarithm cannot simply be dropped for the equally spaced bank. There is an unbounded sequence M with h=M^(-2) along which the sup residual is
```
Ω(h^(3/2) M^(-1) log log M).
```
This leaves a log/log-log gap for that bank and does not lower-bound unequal banks. It concerns the marked Pell prefactor, not unrestricted Erdős #367.

## Align a finite harmonic packet

Write t_ℓ=2πMℓ/log B. From the [sampled Mellin formula](https://github.com/eliottcassidy2000/math/blob/276ba05fc9f6c152d299e4ba7693d62bb3a00922/research/hardy-erdos367-uniform-bank-post-gamma-joint-window.md) and complex Stirling, the discrete contribution at bank harmonic ℓ≥1, after centering, has leading form
```
C (h^(3/2)/M) ℓ^(-1)
  exp(iπ/4 + iℓ L_(h,M) − i t_ℓ log ℓ) · ζ(3/2−it_ℓ),
```
where C>0 depends only on the fixed kernel and L_(h,M) is real and independent of ℓ. To see the constant phase, combine the negative dual Poisson phase (3/2)π/2 with the Stirling phase −(3/2−1/2)π/2. The Cantor coefficient has positive real leading constant times (Mℓ)^(-2), by the [Bernoulli-profile computation](https://github.com/eliottcassidy2000/math/blob/cef5599f3c0e896dbe32f7b32dec748dddfe05f5/research/littlewood-erdos367-uniform-bank-bernoulli-limit-profiles.md). Uniformly for ℓ≤K and M≥K², the relative-to-scale error in the individual bracket is O(hMK+1/M), because the negative dual term has uniform ζ-approximation error O(h(1+t_ℓ)), the opposite dual side is exponentially small, and the Gamma partner is smaller than any polynomial when h=M^-2. Here scale for a coefficient means h^(3/2)/(Mℓ).

Choose a fixed finite Dirichlet-series head 1≤m≤H so the omitted tail of ζ(3/2−it) is less than a small absolute constant. Take K≥H. Simultaneous Dirichlet approximation to the K−1 phases K² log_B j for 2≤j≤K gives M divisible by K², with K²≤M≤K²(C₀K)^(K−1), such that
```
||M log_B j|| ≤ 1/(C₀ K)        (2≤j≤K)
```
for a sufficiently large fixed C₀ (round C₀K up if needed). Thus for every ℓ≤K the nonlinear factor exp(−i t_ℓ log ℓ) and every m≤H in the zeta head have phase within 2π/C₀ of 1, since the additional multiplier ℓ is at most K. Translate the rescaled phase to remove ℓ L_(h,M). The real parts of all the first K normalized harmonics are now bounded below by the same positive constant: the common π/4 phase has positive cosine, the controlled zeta head is close to its positive sum, and the tails and asymptotic errors are too small to change the sign.

Apply the Fejér mean of degree K to the rescaled residual at that translated phase. It keeps only these controlled terms, with weights 1−ℓ/(K+1), so its value is bounded below by a constant times h^(3/2)M^(-1) Σ_(ℓ≤K)(1−ℓ/(K+1))/ℓ. Fejér averaging cannot increase the sup norm. The sum grows like log K and the size bound on M gives log K ≫ log log M. Taking K→∞ gives the asserted subsequence, entirely inside the post-Gamma window hM→0. The ordinary first-mode lower bound holds without choosing phases; the larger subsequence lower bound specifically uses coherent recurrence of several harmonics.
