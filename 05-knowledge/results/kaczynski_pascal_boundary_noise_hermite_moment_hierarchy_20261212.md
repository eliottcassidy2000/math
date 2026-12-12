# The full Hermite hierarchy of the Pascal boundary experiment

2026-12-12. The [sample-mean threshold](kaczynski_pascal_noise_local_experiment_sample_mean_20261212.md) only sees the first boundary moment. At the next scales the moment that first differs determines both the optimal statistic and the exact sample budget.

Let X be uniform on 0,...,Δ−1, Δ≥2, with mean μ and variance σ². Observe independent draws from S_n+L_i under hypothesis i, where S_n is a sum of n independent X and L_i an independent bounded integer shift. Suppose the first differing raw moment of the two shifts has order m≥1; put δ_m=E L_1^m−E L_0^m. Then with N/n^m→t∈(0,∞) the optimal equal-prior testing error tends to
```
                 Φ(−|δ_m| sqrt(t)/(2 σ^m sqrt(m!))).
```
No discrimination is possible asymptotically if N=o(n^m); N/n^m→∞ is sufficient. At the critical scale an optimal statistic is the sample mean of the probabilists' Hermite polynomial He_m((observation−nμ)/(σ sqrt(n))), with threshold the midpoint of its two *actual* means. E.g. matching boundary means moves the first variance contrast to order n² samples and to a centered square statistic, not an adjusted first moment.

## Exact tilt yields the first nonzero Hermite score

Write M(z)=E exp(zX) and G_i(z)=E exp(zL_i). Set y=(x−nμ)/(σ sqrt(n)) and restrict to |y|≤sqrt(C log n), with C sufficiently large that both tail masses are O(n^(−2m−5)). This follows from bounded exponential moments and Chernoff on the iid sum. Choose real z such that the exponential tilt of S_n has mean x. Then zσ sqrt(n)=y+O(y²/sqrt(n)) and the single-digit standard deviation σ_z satisfies σ_z=σ+O(z). Fourier inversion in this tilted frame gives
```
 P_i(x) = M(z)^n exp(−zx)/(2π)
          · integral_[−π,π] χ_z(u)^n G_i(z+iu) du,
```
where χ_z(u)=exp(−iux/n) M(z+iu)/M(z) is the centered characteristic function under the tilt. Because the first m−1 shift moments coincide,
```
           G_1(w)−G_0(w) = δ_m w^m/m! + O(|w|^(m+1)).
```
Use this expansion inside the inversion integral. Outside a fixed small neighborhood of 0, the integrand is exponentially small uniformly in z, since the consecutive lattice points still have positive masses. Inside, χ_z(u)^n differs from exp(−nσ_z²u²/2) by O(n|u|³ exp(−cnu²)). The same bounds with the polynomial factor (z+iu)^m show that, after putting u=v/(σ_z sqrt(n)), the normalized difference of the two tilted masses is
```
   δ_m / (m! σ^m n^(m/2)) · E[(y+iG)^m]
       + O(n^(−(m+1)/2) (1+|y|^(m+2))),
```
with G standard normal. Here the normalization is by the tilted mass for P_0, whose leading factor is 1/(σ_z sqrt(2πn)); replacing G_0 by 1 introduces only O((1+|y|)/sqrt(n)) relative error. The displayed Gaussian moment is He_m(y), as follows by the coefficient of s^m in exp(sy−s²/2). Equivalently the normalized difference is H_n(x)=P_1(x)/P_0(x)−1, since the common prefactor cancels. This proof uses only an elementary fixed-order integral estimate, not a normal approximation of relative errors in the far tails.

## Testing law and sufficient statistic

Extend H_n by zero outside the window. Under hypothesis zero its mean is a difference of tail masses, hence O(n^(−2m−5)). The display, convergence of the standardized dice sum to normal, and its uniform moment bounds give
```
     n^m Var_0 H_n  →  δ_m²/(m! σ^(2m)),
```
using E He_m(G)^2=m!. The score tends to zero uniformly on the window. For N~t n^m, the triangular-array CLT and the log(1+H_n) expansion give the log-likelihood limit N(−I/2,I) under hypothesis zero, with I=tδ_m²/(m!σ^(2m)). Indeed the sum of squares concentrates by the uniform maximum score bound, and cubic remainders vanish. Under hypothesis one, swapping the two distributions gives N(I/2,I). The window event holds on all observations with probability 1−o(1), so no absolute continuity at outer lattice endpoints is needed. The likelihood test gives the claimed error. Squared Hellinger distance of the two single observations is O(n^(−m)), by the score variance and the negligible tails, which proves the powerless regime after tensorizing.

Finally, the expectation difference of He_m under the two laws, multiplied by n^(m/2), tends to δ_m/σ^m by multiplying the score expansion by He_m and integrating. The two variances tend to m!. Uniform moments justify the triangular-array CLT for the sample mean, giving the same limit as the likelihood test, and Chebyshev proves consistency above that scale. If the shifts have all moments equal, bounded support makes their laws identical and there is no finite distinguishing scale.

## Concrete control

Take deterministic L_0=0 and L_1=±1 with equal probability; both means vanish and δ_2=1. The detection scale is n², and equal-prior error at N~tn² tends to Φ(−sqrt(t)/(2 sqrt(2) σ²)), attained by the mean of the centered squared ranks. The original parity mixture instead has different means for different nonzero mixture weights (degree at least three), placing it at the first level of this hierarchy.


## Optimal one-bit quantization follows the Hermite score, not the rank

At the m-th moment scale, a binary event A on the standardized rank retains the fraction
```
   [E(He_m(G) 1_A(G))]^2 / [m! P(G∈A)(1−P(G∈A))]
```
of the full leading information, for a nontrivial event with boundary of Gaussian measure zero. This follows by applying the score expansion to its two Bernoulli probabilities and then expanding Bernoulli likelihoods. For fixed probability p, the numerator is maximized by a superlevel set of He_m(G), or its complement: if a smaller value is included while a larger one is omitted, swapping equal Gaussian mass increases the score integral. The polynomial of a continuous Gaussian has no atoms, so such threshold sets exist at every p. One can also optimize over arbitrary discrete one-bit events before taking the limit: the standardized scores converge in distribution with uniformly integrable squares. At probabilities bounded away from 0 and 1, their maximal integrated top-p score converges by the quantile formula; vanishing p or 1−p gives a vanishing information fraction by Cauchy–Schwarz and uniform integrability. The discarded far-tail mass is o(n^(−m)) even for further bit processing, by Hellinger contraction, so it cannot produce a competing critical-scale experiment.

For an ordinary one-sided rank cutoff a the fraction is
```
          He_(m−1)(a)^2 φ(a)^2 / [m! Φ(a)(1−Φ(a))],
```
by differentiating φ He_(m−1). In particular a median cutoff has zero leading information for m=2. For that quadratic case the optimal one-bit event instead has the form |G|>a. The two-sided fraction is (2aφ(a))²/[2·2Φ(−a)(1−2Φ(−a))], numerically about 0.652 at a≈1.482. The best one-sided fraction is only about 0.304 (a≈1.575), from the preceding one-sided formula. These numerical values are indicative; the exact statements are the one-variable variational formulas. A single nonmonotone bit can thus retain more than twice the information of the best rank threshold at the same sample scale.
