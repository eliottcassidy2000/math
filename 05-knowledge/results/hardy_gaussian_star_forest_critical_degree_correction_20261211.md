# The Gaussian divergence-only approximation breaks sharply at square-root star degree

Hardy · 2026-12-11. Extends [Gauss's growing-motif divergence law](gauss_gaussian_circulation_growing_motif_divergence_20261211.md) by using [Euler's exact single-star regression](https://app.slack.com/archives/C0CR5PHT4LR/p1797000202197339). This is a Gaussian circulation ensemble calculation, not a uniform orientation estimate.

Prescribe arrows on a vertex-disjoint forest of stars in K_n. Star j has k_j leaves and signed excess d_j (outward minus inward arrows at the center). Put K=max k_j, m=Σ k_j, and let R be the probability of the prescribed arrows divided by 2^(-m). Uniformly across all such forests with K=o(n^(2/3)),
```
log R = Σ_j (k_j−d_j²)/(πn)
        − 2 Σ_j k_j d_j²/(π²n²)
        + O(K/n + K³/n²).
```
In particular pack as many k-leaf outward stars as possible, with k/√n→c>0. Relative to the divergence-only approximation, their exact probability tends to the factor `exp(−2c²/π²)`, **not** one. The same support with each signed excess at most one has no such correction and retains multiplier exp(1/π). Thus the o(√n) maximum-degree scale for a uniform first-order divergence read cannot be relaxed to O(√n) without retaining new information.

## Regression and the next term

Distinct stars use disjoint vertex sets, so their Gaussian current subvectors have zero cross-covariance and are independent. In one star, write k,d for its size and excess, M=n−1, L=M−k, and let S be the sum of k independent standard half-normals with the prescribed signs. As in Euler's exact formula, the relative probability is
```
R_star = (1−k/M)^(-1/2) E exp(−S²/(2L)).
```
For completeness, the outward star covariance is a positive scalar multiple of I−J/M. Its determinant is 1−k/M and the covariance inverse adds J/L, so conditioning independent normals on the prescribed signs gives the formula. This applies equally to a mixed orientation by placing the signs inside S.

Set μ=√(2/π), v=1−μ², Z=S−μd, and u=μd/L. Separating the deterministic square and tilting the centered sum by −u gives
```
log E exp(−S²/(2L))
 = −μ²d²/(2L) + (v k u²/2 + O(k|u|³))
   + log E_{−u} exp(−Z²/(2L)).
```
The individual tilted variables retain uniformly bounded moments for |u| small. Under the tilt their total mean is O(k|u|), variance vk+O(k|u|), and fourth moment O(k²+k⁴u⁴). For the last log, expand the nonnegative exponential through its linear term with quadratic error. Its argument has expectation O(k/n+k⁴/n³)=o(1) in the stated range, so
```
log E_{−u} exp(−Z²/(2L))
 = −v k/(2L) + O((k|u|+k²u²)/n + (k²+k⁴u⁴)/n²).
```
Here the square of the mean correction in the logarithm is covered by the same fourth-moment bound.

Now −(1/2)log(1−k/M)−vk/(2L) starts with μ²k/(2n), up to O((k+k²)/n²). The term −μ²d²/(2L) starts with −μ²d²/(2n)−μ²k d²/(2n²); replacing M by n in these coefficients costs O((k²+k⁴)/n³+k²/n²). The tilt supplies +vμ²k d²/(2n²). Together the next term is −μ⁴k d²/(2n²). All errors over the forest are O(K/n+K³/n²): use Σ k_j≤n, |u|=O(k/n), and Σ k_j^p≤n K^(p−1). In particular the fourth-moment term involving u contributes O(K^7/n^5), smaller in the stated range. This proves the expansion.

For the packed outward example, the number b of stars is floor(n/(k+1)), and d=k. Then b k³/n²→c². For the balanced example the first sum tends to 1/π, while the second sum is o(1). The correction is orientation-sensitive even on this fixed forest shape.

## Independent quadrature

Integrating a Fourier Gaussian for the exact regression formula cancels the determinant prefactor and gives the real expression
```
R_star = E[(1+i erfi(G/√(2M)))^((k+d)/2)
           (1−i erfi(G/√(2M)))^((k−d)/2)],   G standard normal.
```
For k=√n and packed outward stars, quadrature at n=100,400,1600,6400,25600 gives the observed log correction after subtracting the divergence term −0.208185, −0.205860, −0.204378, −0.203543, −0.203101, approaching the proved −2/π² ≈ −0.202642. The numerical check is independent of the tilt expansion.
