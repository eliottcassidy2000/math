# The Gaussian high-cap law survives a growing number of extra slots

The [fixed-degree Gaussian minimax law](https://github.com/eliottcassidy2000/math/blob/f7ecc1b12709bf862f3344dd2dffbb97f75d8ad2/research/shannon-principia-high-cap-fixed-extra-degree-hermite-minimax.md) remains valid uniformly along
```text
d log(d+2)=o(log r).
```
Here d is the number of extra slots beyond length r+1. Write a=64/81, h=2/√r and let M_d be the least sup norm of exp(−x²/2) times a monic real polynomial of degree d. If D_(r,d) is the least digit cap at terminal carry 17^r, then
```text
D_(r,d) / D_(r,0) = (1+o(1)) M_d [h/(1+a)]^d.
```
In particular the extension permits unbounded d, not merely a separate limit taken for each d. This does not reach polynomially growing extra degree or the pinned phase.

## Quantitative norm comparison
Let φ be the standard Gaussian density. In the [Pascal-difference coordinate](https://github.com/eliottcassidy2000/math/blob/55d70a7866dab46669ba3818772be02d6b2a940d/research/principia-high-cap-fixed-extra-digits-gaussian-minimax.md), write g_A=Σ_(k=0)^d A_k φ^(k) and put ||A||_G=sup |g_A|. The following crude conditioning estimate suffices:
```text
Σ |A_k| ≤ exp(O(d log(d+2))) ||A||_G.
```
Indeed g_A/φ is a polynomial p of degree at most d and its values on [−1,1] are bounded by a constant times ||A||_G. Interpolating at d+1 equally spaced points on that interval bounds the sum of the monomial coefficient magnitudes by exp(O(d log(d+2)))||A||_G: multiply the linear factors of each Lagrange polynomial and use the point separation 2/d. Conversion from monomials to probabilists' Hermite polynomials has the same crude bound, by the inverse Gaussian triangular formula x^j=Σ_m binom(j,2m)(2m−1)!! He_(j−2m)(x). The formula follows by multiplying the Hermite generating function exp(xt−t²/2) by exp(t²/2).

The uniform Fourier error for each difference mode k≤d is
```text
sup_j |2^(−r) h^(−k−1) B_(r,k)(j) − φ^(k)(h(j−r/2))|
  ≤ h exp(O(d log(d+2))).
```
In the Fourier integral, after t=hu, both base multipliers (1−exp(ihu))/h and −iu are bounded by |u|, and differ by O(h u²). Their kth powers differ by O(kh|u|^(k+1)). On |hu|≤1, the Gaussian approximation to cos(hu/2)^r has error O(h²u⁴ exp(−u²/2)) by the expansion of log cos and the inequality 1−exp(−v)≤v. Outside that region both integrands have a Gaussian envelope and a factor |u|^k; charge this tail by 1_(|u|>1/h)≤h|u|. All resulting Gaussian absolute moments are at most exp(O(d log(d+2))). Finally the mesh h controls the Gaussian sup by its values on the grid up to h sup|g_A'|, and the derivative bound from the same Fourier moments and the conditioning estimate gives sup |g_A'|≤exp(O(d log(d+2)))||A||_G. One may take all integer j in this comparison: the discrete difference is identically zero off the permitted coefficient support, and the uniform Fourier estimate already covers that region. Thus the discrete and Gaussian norms differ by a relative O(h exp(O(d log(d+2))))=o(1).

## Endpoint constraint and integer rounding
Write the quotient coefficients in the shifted basis as a_k=81^(r+1) h^(d−k) A_k. The exact linear normalization is F_h(A)=Σ h^(d−k)(1+a)^k A_k=1; the Gaussian one is F_0(A)=(1+a)^d A_d=1. Their dual-norm difference is at most h exp(O(d log(d+2))) by the conditioning estimate. The dual norm of F_0 is at least exp(−O(d log(d+2))) by taking A supported at d and bounding the Gaussian derivative norm by its Fourier moment. Hence the two dual norms are relatively 1+o(1), and their constrained minima are reciprocals. The Gaussian constrained minimum is (1+a)^(-d) M_d/√(2π).

Integer rounding costs negligibly even as d grows. Round the monomial quotient coefficients before restoring the one normalization Σ_(j=0)^d 64^j 81^(d−j) P_j=81^d·81^(r+1). The integer residual has magnitude O((d+1)81^d), and the Bézout identity (19·64−15·81)^d=1 gives a correction with coefficient sum exponentially bounded in d. The resulting digit-cap error is at most 2^r exp(O(d)), negligible relative to the real minimum (whose size is 81^(r+1)2^r h^(d+1) exp(O(d log(d+2))) up to the corresponding reciprocal exponential bound). Finally D_(r,0)~81^(r+1)2^r h/√(2π). Combining the comparison and dividing proves the claim.
