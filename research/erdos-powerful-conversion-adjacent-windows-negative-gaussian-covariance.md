# Adjacent powerful-block conversion costs are negatively correlated

**Proved for fixed fullness r≥2, growing width k, and subpolynomial k in the sample size.** Let L_r(n,k) be the logarithm of the ratio between the r-full part of the whole consecutive product and the product of the r-full parts of its k named entries. Let μ_r(k) be its exact CRT mean. Then the pair
```
(L_r(n,k)−μ_r(k), L_r(n+k,k)−μ_r(k)) / sqrt(k log k)
```
converges to a centered bivariate normal with both marginal variances V_r and off-diagonal covariance −C_r. This holds first under uniform CRT, and also for n chosen uniformly from [N,2N] whenever k→∞ and k=N^o(1).

For r=2,
```
V_2 = 8 log 2 − log π − 4,
C_2 = 4 + 6 log 3 − 15 log 2.
```
Thus the limiting correlation of two immediately adjacent *disjoint* windows is about −0.48562. The variables are log **conversion ratios**, not the powerful parts themselves. This builds on the [local conversion card](https://github.com/eliottcassidy2000/abstract-structures/blob/8739ac2bec5d8bf483d56575e5a56920de5cdd6a/abstract-concepts/erdos-367-935-exact-local-powerful-block-conversion.md), [Euler's empirical moment transfer](https://github.com/eliottcassidy2000/math/blob/f5e9674c95ddac80a9d67ba51bd120fb3540ded7/research/erdos-powerful-block-typical-seam-subpolynomial-width.md), and [Cauchy's higher-full marginal law](https://github.com/eliottcassidy2000/math/blob/d65e83f8d22b4801a122bf0605cff9ae09b2a9f2/research/erdos-higher-full-growing-width-conversion-gaussian-short-windows.md). The archive analogy is a shared clock read with a marked displacement, not two freshly sampled residue tapes.

## A prime supplies complementary extra hits

At p let m=floor(k/p), a={k/p}. Ignore incidences at p² or above for a moment. The p-hit counts in the two windows are m+I and m+J. Each indicator has expectation a. Since their union is exactly one interval of length 2k, I+J is either floor(2a) or ceil(2a). If a≤1/2 the two cannot both be one; if a≥1/2 they cannot both be zero. It follows that
```
Cov(I,J) = −min(a,1−a)²
```
exactly. The conversion exponent in this approximation is f(c)=c if c≥r and 0 otherwise, where c is the hit count. Its jump D_r(m)=f(m+1)−f(m) is zero for m<r−1, r for m=r−1, and one for m≥r. Thus the local variance kernel is D_r(m)² a(1−a), and the covariance kernel is −D_r(m)² min(a,1−a)².

To justify deletion of p² coincidences, first remove primes p≤sqrt(2k), whose total variance and covariance are O_r(sqrt(k)log²k): the exponent varies by O_r(1) over residues. For large k these small primes always have at least r p-hits; then the exponent is a sum of the counts at p,p²,…,p^(r−1) minus (r−1) times the count at p^r, so each count's range is at most one. For p>sqrt(2k), each window can hit at most one multiple of p². The exact conversion differs from the approximation on this event only, and by O_r(1): if the p-hit count is already at least r, the change is bounded by the r cutoff, and if below r then both exponents are bounded by r. The chance of either event is at most 2k/p². The error in total weighted covariance or variance is at most O_r(∑_{p>sqrt(2k)}(k/p²)log²p)=O_r(sqrt(k)log²k).

With u=p/k, the prime number theorem now gives the variance and covariance constants as integrals over 0<u<1 of their displayed kernels at m=floor(1/u), a={1/u}. Truncating the integral to u≥δ before using the PNT avoids any issue at 0; the omitted part costs O_r(δ) by the bounded local kernels and the Chebyshev bound. Equivalently define
```
C_r = r² I_(r−1) + ∑_{m≥r} I_m,
I_m = ∫_0^1 min(a,1−a)² /(m+a)² da.
```
The same expression with a(1−a) gives V_r. Both are positive with C_r<V_r, strictly because min(a,1−a)²<a(1−a) away from a=1/2 and the endpoints.

For evaluation, split I_m at 1/2:
```
I_m = 2 + 2m log m − 2(m+1) log(m+1) + 2 log(m+1/2).
```
The sum for m≥1 telescopes against log Γ(M+3/2) and tends to log 8−2 by Stirling. Adding 3I_1 for r=2 gives the stated C_2. The analogous integral for the variance is (2m+1)log((m+1)/m)−2; summing with the r=2 jump weight gives the known V_2.

## Transfer the marked pair, not the whole residue bank

The joint local pair is a function of one residue modulo p^r, not two independent residues. Over CRT, these centered pairs are independent across primes, with coordinates bounded by O_r(log k), so the triangular-array Gaussian criterion for every fixed linear combination applies. For empirical starts, expand a fixed moment of any such linear combination. Each summand reads at most that many primes, with modulus at most k^(r times moment order). The uniform interval error is at most that modulus divided by N. Summing at most k raised to the moment order such terms, each bounded by O_r(log k) raised to that order, gives o(1) after normalization whenever k=N^o(1). Moment determinacy and the linear-combination criterion transfer the joint Gaussian. No claim of total variation for the full bank is involved.

Direct finite check for r=2: enumerate every residue modulo p² at each p<k for k=12,24,48,96,192. The corresponding correlation values are approximately −0.3781, −0.4299, −0.4442, −0.4611, −0.4338; finite prime fluctuations need not converge monotonically. The sign and constant come from the analytic covariance calculation, not a fit.
