# A uniform Gaussian lower constant for the four-port flux

Use the [single-fan trimmed reduction](https://github.com/eliottcassidy2000/math/commit/50a75102e163942add141b3f26b8dcd98a331bff). Its leading gain M(S) is the maximum of the scalar trimmed read obtained by sorting Su off the support of one balanced fan. A random paired fan already proves the uniform estimate
```
liminf M(S)/n^(3/2) ≥ c_G = 4(φ(0)+φ(Φ^(-1)(3/4)))/(3√3)
                         = 0.5517304303496… .
```
Here φ and Φ are the standard normal density and distribution function, and the limit infimum ranges over all doubly regular cores of increasing order. This quantifies [Hadamard's paired-fan median mechanism](https://github.com/eliottcassidy2000/math/commit/10683bac0d444bc1b0a7c55f5d0995b6daac35d2); it is not a claim of a Gaussian maximizing fan or a universal limiting optimum. The spectral ceiling from the trimmed reduction is sqrt(5)/3.

## 1. One and two rows become Gaussian, uniformly in the core

Choose a uniform even-size support I of size k₁=n/3+O(1). Pair it uniformly, and assign independent signs ε to its pairs: a pair (a,b) contributes ε(e_a−e_b) to u. Conditional on one or two fixed row labels being outside I, the ordered pairs are sampled without replacement from the remaining N=n−O(1) sites. For rows r,s, the conditional sign covariance of (Su)_r,(Su)_s is the sum over the k₁/2 pairs of
```
(S_ra−S_rb)(S_sa−S_sb).
```
For two independent ordered distinct sites from the N sites, the expectation of this product is
```
2 [ Σ_i S_ri S_si − (Σ_i S_ri)(Σ_i S_si)/N ]/(N−1),
```
where all sums omit the reserved sites. The row-sum and Gram identities S1=0 and SSᵀ=nI−J give expectation 2+O(1/n) on the diagonal and O(1/n) off it, uniformly: omitting only the reserved sites changes those sums by O(1).

The variance of each covariance sum is O(n). Every summand is bounded, and two *different* pairs in the matching have the law of two independent ordered distinct pairs conditioned to be mutually disjoint. The excluded collision event has probability O(1/n), so their covariance is O(1/n). Summing the O(n) single-pair variances and O(n²) such covariances proves the bound. After dividing by k₁, the diagonal conditional covariance converges in probability to 1 and the off-diagonal covariance to zero.

Conditional on the pairs, the normalized sign sums have independent summands with coefficients O(1/sqrt(n)) in every fixed linear combination. Expanding log cos in their characteristic function gives the Gaussian characteristic function for the conditional covariance, with an error O(1/n) for each fixed frequency. The covariance concentration then shows that a reserved row (Su)_r/sqrt(k₁) is asymptotically N(0,1) and two reserved rows are asymptotically independent standard normals. All bounds are uniform in the DRT and row choices.

## 2. From two rows to the empirical trimmed read

Let μ_n be the empirical distribution of (Su)_j/sqrt(k₁) on j outside I. For any fixed real t, the first and second moments of μ_n((−∞,t]) converge to Φ(t) and Φ(t)². Indeed condition on the relevant row(s) being absent and apply the preceding one- and two-row facts; the combinatorial chance of absence cancels exactly the denominator of each empirical sum, apart from the vanishing diagonal part in its second moment. Thus the empirical distribution converges in probability to the Gaussian. This convergence also holds for integrated absolute quantile difference: by the deterministic Gram identity and the balanced signs,
```
Σ_(all j) (Su)_j² = n k₁,
```
so the empirical second moment on the complement is at most n/(n−k₁). To see the claimed stronger convergence, truncate the tails using this second moment, and on the remaining bounded interval use a finite CDF mesh. Integrated absolute CDF difference equals integrated absolute quantile difference on the line (both are the area between the monotone graphs); the truncation error is O(1/L) at truncation radius L.

The prescribed weight list on the complement is asymptotically −2,−1,+1,+2 on successive quartiles. Its bounded weights and the same tail bound make the normalized trimmed sum converge in probability to the Gaussian quantile read: O(1) shifts in the cut positions have vanishing contribution, e.g. by Cauchy–Schwarz. This read equals E[|G|]+E[|G| 1_{|G|≥q}]=2φ(0)+2φ(q), for G standard normal and q=Φ^(-1)(3/4). The factor (n−k₁)sqrt(k₁)/n^(3/2) tends to 2/(3√3), proving the constant. A maximum is at least a value in this typical range for large n. The conclusion concerns the full squared-triangle defect of regular four-port extensions, not the old Gram block alone.
