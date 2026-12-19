# Resampling ordinary marks and resampling seams leave different noise signatures

For a fixed n-pair controller, couple two fair polarity markings by keeping each bit with probability ρ independently and otherwise redrawing it fairly. Allow separate parameters ρ_e for ordinary comparisons and ρ_s for seams. The [uniform Gaussian law](https://github.com/eliottcassidy2000/math/blob/44e715e2492fb9a204ba44401d1c9112660f9207/research/chan-pak-random-mirror-controller-uniform-gaussian-law.md) then has the following bivariate refinement. For any sequence of controllers and any fixed 0≤ρ_e,ρ_s≤1, the two normalized mirror counts converge jointly to two standard Gaussians of correlation **ρ_e²**, independent of ρ_s. But if *only* the seams are resampled, their count difference has a smaller Gaussian fluctuation, at relative scale **1/n** rather than 1/sqrt(n).

## Leading covariance

Write d_i for controller outdegrees, let S_i sum its d_i independent comparison signs, and let m_i be its seam sign. Use primes for the coupled copy. The quadratic owner variable is Z_i=d_i−S_i²−m_i S_i. The exact covariance of paired quadratic owner variables is
```
Cov(Z_i,Z_i') = 2d_i(d_i−1)ρ_e² + d_i ρ_e ρ_s.
```
A degree-two comparison pair survives only if both marks are paired across copies, giving ρ_e². Seam/comparison terms similarly give ρ_eρ_s. Orthogonality of distinct Walsh characters holds under this diagonal noise coupling. The higher terms are O(n^(-2)) in relative variance, as in the Gaussian law, so the covariance of standard normalized counts tends to ρ_e². A linear combination of the two quadratic owner sums is again a sum of independent variables over i, with the same uniform fourth-moment bound O(n^5). Lyapunov and the Cramér–Wold criterion prove the joint statement when the limiting combination variance is nonzero; a zero variance combination converges to zero by the variance bound.

## Smaller fluctuation from changing only the seams

Assume ρ_e=1, ρ_s<1. Then all characters containing no seam cancel exactly, and the quadratic difference is just −Σ_i (m_i−m_i')S_i. It has variance 2(1−ρ_s)Σ_i d_i = (1−ρ_s)n(n−1). The owner fourth moments sum to O(n³), so the normalized sum is asymptotically Gaussian.

To verify the remainder at this finer scale, every surviving higher character contains a seam. By the [Walsh spectrum](https://github.com/eliottcassidy2000/math/blob/a6859cdb14beda02d493c19b71a0e03c61741597/research/chan-pak-mirror-controller-exact-walsh-spectrum.md), it contains **at most one** seam (a half-order has only its last-pair seam); it also selects two controlled tests at each of k owners. The number of candidate characters of degree 2k with a seam is at most n·(n−1)·binom(n−1,k−1)·(n²/2)^(k−1). This saves a factor O(k/n) relative to the ordinary level count. Apply the same squared coefficient bound from the Gaussian law; summing k≥2 now gives O(n^(-3)) relative variance. The factor from the difference of two coupled copies is at most four. Thus the higher-level contribution vanishes after multiplying by n, and
```
n(F_n−F_n')/n!  ⇒  Normal(0,1−ρ_s).
```
This resolves what the leading Gaussian comparison hides: boundary marks are asymptotically invisible at the bulk scale but dominate when comparing two identical interiors. It is a statement about mirror-fixed counts, not general Chan–Pak prime coverage.
