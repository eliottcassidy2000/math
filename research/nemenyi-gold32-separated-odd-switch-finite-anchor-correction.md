# Exact finite anchors for the widely separated odd-return switch

The [separated-scale result](https://github.com/eliottcassidy2000/math/blob/2782c0cbce2971ba38c15fdf0ce8c356e1f05daf/research/cauchy-gold32-separated-odd-return-switch-scales.md) puts a tie at inactivity asymptotic to 1/(2 sqrt(nm)) for odd m/n→infinity, n→infinity. That leading approximation can be improved without assuming any upper restriction on m/n. In particular do not replace the short length's central binomial coefficient with its first asymptotic term if m is so large that 1/n dominates sqrt(n/m).

Let P_j be the lazy walk return after j steps, with inactivity epsilon. Define
```
C_k = binom(2k,k)/4^k
J_m = (1/pi) integral_0^1 x^m /sqrt(1-x²) dx
eps0 = J_m / (n C_((n−1)/2)).
```
Let U and V be the averages of (1+x)^(-1) and (3/2)(1+x)^(-2) under the probability density proportional to x^m/sqrt(1−x²) on [0,1]. Put K=n−1 and A=(n−1)(4n−7)/6. In a neighborhood with epsilon/eps0→1, there is a tie, and every tie there has
```
epsilon/eps0 = 1 + (K+U) eps0
  + [(2K+U)(K+U)+V-A] eps0²
  + O((n eps0)^3).
```
This is a local statement, not a global uniqueness claim. As m/n→infinity, sqrt(n/m) tends to zero. The two displayed corrections have leading values sqrt(n/m)/2 and n/(3m), respectively. Those statements apply to the corrections separately; replacing the exact anchor and first correction by their leading approximations need not preserve a second-order expansion in this unrestricted regime.

## Proof

For the short walk, condition on the number of inactive steps. The single inactive step contributes n epsilon (1−epsilon)^(n−1) C_((n−1)/2). Three inactive steps add a relative quadratic term with coefficient
`binom(n,3) C_((n−3)/2)/(n C_((n−1)/2)) = (n−1)²/6`.
Combining this with the second term of (1−epsilon)^(n−1) gives A. Uniformly for epsilon comparable to eps0, the normalized short return is
`P_n/(n epsilon C_((n−1)/2))=1−K epsilon+A epsilon²+O((n epsilon)^3)`.
Indeed contributions with 5≤J≤n/2 are O((n epsilon)^4) after normalization, since their conditional simple-walk return is at most a constant times the one-step conditional return. The binomial tail J>n/2 is smaller than this order as well (for sufficiently large n, use the factorial-moment bound on the event of at least floor(n/2) inactive steps).

For the long walk use the positive Fourier endpoint with spectral variable x. Its density is the epsilon=0 density multiplied by (1−2epsilon/(1+x))^(-1/2). Expand uniformly in x; it gives 1+U epsilon+V epsilon²+O(epsilon³) after dividing by J_m. Since m is odd, the negative endpoint subtracts a term of relative size O((1−2epsilon)^(m+1/2)), by substituting x=−(1−2epsilon)y and bounding the remaining square root against the positive endpoint beta integral. Because m eps0 is of order sqrt(m/n), this remainder is smaller than any fixed power of n eps0. Thus the normalized long return is
`P_m/J_m = 1+U epsilon+V epsilon²+O((n eps0)^3)`.
The basic asymptotic eps0~1/(2 sqrt(nm)) follows by the beta integral and the central binomial estimate.

The opposite signs at epsilon=(1±eta)eps0 for each fixed eta>0 give existence near eps0. At a tie substitute epsilon=x eps0 and equate the two normalized series, first obtaining x=1+O(n eps0), then solving the two displayed coefficients. The resulting linear term in x has coefficient 1+O(n eps0), so the remainder stays cubic in n eps0. This also explains the difference from [the adjacent odd comparison](https://github.com/eliottcassidy2000/math/blob/e3575a2c982348d5fb158c922a33b4e9eb767e9b/research/nemenyi-gold32-odd-odd-switch-critical-scale.md), where the second endpoint cannot be dropped. The [old per-component Watson framework](https://github.com/eliottcassidy2000/math/blob/2472660ac7fe9e6dce3d37b810872b832c15dea0/01-canon/theorems/THM-1665-the-per-component-watson-lemma-and-its-gauge-invariance.md) gives the right bookkeeping principle: first normalize each contribution on its own scale, then balance the two quantities.

This concerns the abstract walk, not arithmetic rank or prime adjacency.
