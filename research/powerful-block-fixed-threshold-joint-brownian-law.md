# Joint ordinary-measure threshold fluctuations on one CRT start

Extends [Shannon's fixed-threshold ordinary-measure CLT](https://github.com/eliottcassidy2000/math/blob/cd99efb7da9c346a33a60ef17526e31881e5952e/research/shannon-erdos367-935-fixed-threshold-ordinary-log-ratio-clt-and-pressure.md), not the independent choice of a new start for each threshold. Fix any finite collection of thresholds j≥2, and draw the same start uniformly modulo the common CRT period for the largest threshold. Let X_{n,j}=(log R_j-E log R_j)/sqrt(n log n).

For independent centered Gaussians Y_a of variances I_a=(2a+1)log(1+1/a)-2, the whole finite vector converges to
X_j = j Y_(j−1) + sum_(a≥j) Y_a.
The sum converges in L². In particular for j<k the covariance is
C_k=k I_(k−1)+sum_(a≥k) I_a,
independent of j. The variance is V_j=j² I_(j−1)+sum_(a≥j) I_a.

Proof: for p>sqrt(n), except for the p²-collision event of probability O(n/p²), the number of p-multiples is a+Bernoulli(r) for a=floor(n/p) and r=(n-ap+1)/p. The SAME Bernoulli variable drives every threshold, with its coefficient c_{a,j}=j for a=j−1, 1 for a≥j, and zero otherwise. Each fixed linear combination of the centered exponents has uniformly bounded local range. The same negligible p²-event bounds as in the scalar proof apply to that combination and the prime-counting estimate removes p≤sqrt(n) and the small-proportion tail. PNT gives covariance sum_a c_{a,j} c_{a,k} I_a. Lindeberg and Cramér–Wold give the vector assertion.

An equivalent Gaussian realization is B(C_j)+eta_j with a standard Brownian motion B and independent eta_j independent of B, of variances j(j−1)I_(j−1). Indeed I_a=integral_0^1 r(1−r)/(a+r)^2 dr strictly decreases and C_j−C_(j+1)=j(I_(j−1)−I_j)>0. Thus the common part uses a decreasing time and the threshold-specific part is independent. This is an identity in law, not a coupling assertion for arbitrary starts. Since I_a~1/(6a²), C_j~1/(3j), whereas the independent variance tends to 1/6 in the limiting Gaussian sequence. No joint uniform-in-j limit for finite blocks is claimed. For thresholds 2 and 3 the covariance is about 0.13733247 and correlation 0.39537677.

The same one-Bernoulli calculation extends the scalar large-deviation pressure to any fixed vector lambda: in Shannon's integral replace lambda c_a by sum_j lambda_j c_{a,j}. This uses the same original start throughout and retains correlations even away from the CLT scale. It does not bound an extremal input in either Erdős problem.
