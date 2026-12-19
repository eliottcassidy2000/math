# Sharp height envelope with all proper marginals and a bounded density ratio

[Euler’s smooth top-order perturbation](./absolute-shtuka-gaussian-winner-hidden-top-order-marginal.md) changes a marked quota with every proper Gaussian marginal fixed. The [sign-parity calculation](./absolute-shtuka-gaussian-full-lower-marginals-parity-height-gap.md) also changes the scalar height at fixed equal-shift quotas. Its sharpness in fact holds in a larger class: **all** joint densities between 1−η and 1+η relative to the independent product, with every proper marginal unchanged, for 0≤η≤1. No conditional-sign model is assumed. The same two parity densities simultaneously attain the upper and lower height for every marked shift vector.

## Cut each threshold by its smaller side

Let μ be the product of continuous one-coordinate laws with finite first moments (Gaussian is the stated special case). Write a candidate joint density w.r.t. μ as 1+g with |g|≤η. If every proper marginal is unchanged then integrating g over any one coordinate is zero almost everywhere in the others. For thresholds t_i and rectangle E=∏{x_i≤t_i}, every coordinate interval can therefore be replaced by its complement at the cost of a minus sign in the integral of g. Take the smaller side in each coordinate. This proves the sharp pointwise estimate
```
|∫_E g dμ| ≤ η ∏_i min(F_i(t_i),1−F_i(t_i)).
```
Let m_i be a median of coordinate i. The perturbation g=η∏ s_i(x_i), with s_i=+1 above m_i and −1 below, meets all zero-marginal constraints. Its box integral is exactly η(−1)^n times the displayed product: each one-coordinate lower-side integral equals minus the smaller probability. The sign is constant over all thresholds, so this construction saturates the pointwise bound **with a common sign at every t**, rather than optimizing each scale using a different joint law.

Now use t_i=t−β_i and integrate the signed differences of the maximum CDF. The full sharp interval of expected shifted heights is
```
E_ind max_i(β_i+X_i) ± η ∫_ℝ ∏_i min(F_i(t−β_i),1−F_i(t−β_i)) dt .
```
Each endpoint is attained by one of the two median-parity densities above; every intermediate point follows by mixture. Finite first moments give integrability of the tail formula. In the Gaussian case at equal shifts the two extreme laws are exchangeable and continuous, so the marked quotas are also fixed at 1/n. Their difference is the explicit half-normal minimum formula from the earlier note.

Smooth bounded perturbations have the same supremum and infimum in the Gaussian case: approximate each median sign by an odd smooth bounded function (for example tanh of a growing multiple of x), and use the corresponding product. Zero proper marginals and the density bound are preserved exactly. Dominated convergence applies to the maximum since its absolute value is bounded by a constant plus Σ|X_i| under the reference law. Thus a smoothness requirement by itself would not recover the missing scalar height.

The bounded-density hypothesis is essential to the upper proof. Nothing here gives sharp extrema among **all** couplings with those marginals, nor a statement about other clauses in the formal source. The [sharp three-column quota region](./absolute-shtuka-gaussian-pair-data-sharp-three-column-quota-region.md) considers unrestricted couplings but a different observable. The [prime-layer cube](./absolute-shtuka-vandermonde-prime-cube-sharp-k-arity.md) is an independent example where satisfying every proper report misses one top-order constraint; the two are not identified as arithmetic models.
