# Uniform Gilbreath chambers have a nondegenerate full-triangle CLT

This extends [Shannon's nearest-match renewal and concentration law](https://github.com/eliottcassidy2000/math/blob/ff5f30a933f411d71da390036439ed49238bdc82/research/gilbreath_uniform_chamber_all_depth_rank_defect_renewal_and_concentration_20261215.md), using [Nemenyi's signed-prefix test and tail bounds](https://github.com/eliottcassidy2000/math/blob/eb765713869eb1ca98348851b25b11fe5fbdccfd/research/nemenyi_gilbreath_threshold_uniform_chamber_exact_counts_20261215.md). The probability law remains a uniform independent fair sign chamber, not a distribution of prime-gap tapes.

Let \(R_N\) be the entire generic rank defect at starting length N, using nearest earlier matches to count a repeated name exactly once. Then
\[
 \frac{R_N-\mathbb E R_N}{N}\Longrightarrow \mathcal N(0,\sigma^2),\qquad
 N^{-2}\operatorname{Var}R_N\longrightarrow\sigma^2,\quad \sigma^2>0.20 .
\]
The centering is the **exact mean**: the previously proved leading \( \mu N^2/2 \) alone need not center fluctuations at scale N.

## Stationarity, summable covariance, and normality

Embed the independent signs in a two-sided \(\mathbb Z^2\) grid of row and offset labels. At an earlier-row/left-endpoint site \((s,i)\) let X be the sum, over dyadic \(g>h\), of the indicator that the g-name is the nearest earlier match for the h-name with those endpoints. The individual pair uses at most g rows and g columns of signs. The stationary variable X has mean μ. If \(X^{[L]}\) keeps only g≤L, the cited tail estimates and Minkowski give
\[
 \|X-X^{[L]}\|_2
 \le \sum_{g>L,h<g}\sqrt{P(g,h)}
 =O(e^{-cL\log L}).
\]
The truncated score is bounded by \(O((1+\log L)^2)\), enough even without using mutual exclusions. Two copies truncated at one third their separation use disjoint signs, so Cauchy–Schwarz gives absolutely summable covariances. For \(A_N=\{(s,i)\ge0:s+i<N\}\), the variance of \(\sum_{A_N}X\) divided by \(N^2\) therefore tends to
\[
 \sigma^2=\tfrac12\sum_{a\in\mathbb Z^2}\operatorname{Cov}(X_0,X_a).
\]
This follows by dominated convergence and the limit \(|A_N\cap(A_N-a)|/N^2\to1/2\) for each fixed a.

Take \(L=C\log N/\log\log N\) with C large. Removing long returns anywhere costs o(1) in L² by the same Minkowski bound. The actual triangle omits pair terms for which \(s+i+g\ge N\); for g≤L their discrepancy from the stationary sum is confined to an O(NL) strip. Centered truncated sums on any set of M sites have variance \(O(M L^2(1+\log L)^4)\): each site has at most O(L²) possibly dependent sites. Thus the centered strip is o(N) in L². The stationary sum, the truncated sum and \(R_N\) have the same limiting normalized variance.

For normality, tile the triangle with blocks of side \(b=\lfloor N^{1/3}\rfloor\), leaving gutters of width \(2L+2\). Discarding the gutters and outer partial blocks loses \(O(N^2 L/b+Nb)\) sites, hence o(N) in centered L² by the preceding bound. The retained centered block scores are independent. Each is bounded by \(O(b^2(1+\log L)^2)=o(N)\). Once positivity of \(\sigma^2\) is established, the usual bounded-array Lindeberg argument applies; equivalently the sum of third absolute moments is at most the maximal block bound times the total variance, o(N³), which controls the characteristic-function remainder directly.

## Positivity: a signed horizontal pair survives all deeper corrections

Use the Walsh products of two adjacent signs in one row. For an interior fixed adjacent pair, the sum of its Fourier coefficients from all placements of \(g\le4\) is \(-3/4\). This is an exact short chamber computation, not an independence heuristic. For each fixed pair type sum the products of neighboring signs within all of its rows, restricted to the nearest-match event; by translation that sum of expectations is the coefficient on one interior adjacent pair. The raw totals (numerators over the indicated instance spaces) are

| (g,h) | sign assignments | nearest matches | adjacent-sign totals by row |
|---|---:|---:|---|
| (2,1) | 4 | 2 | −2 |
| (4,2) | 128 | 16 | −32, 0 |
| (4,1) | 512 | 8 | 8, −16, 8 |

These follow by the signed-prefix recursion. In row notation for g=4,h=1 discard an accepted configuration when the last length-two row itself satisfies the g=2,h=1 test. The indicated choices can be replayed simply by traversing the 644 assignments, with no sampling.

For any deeper (g,h), the absolute contribution to the same Fourier coefficient is at most \(P(g,h)\sum_{j=h+1}^g(j-1)\): this is the total number of possible locations of an adjacent pair in the event's sign rows times the upper bound on a single coefficient. For g=8, the three exact probabilities give total less than 0.094. The entire g=16 contribution is bounded by \(120\cdot0.000108469<0.013017\); g=32 by \(496\cdot0.000000000861\); and g≥64 by summing \(\binom g2(\log_2 g)2^{-(1+\log_2 g)g/8}\), less than \(10^{-12}\). The full long contribution is therefore strictly below 0.11 in magnitude, even for finite triangles. Every horizontal pair at a fixed distance, say 6, from the triangular boundary has coefficient of magnitude greater than 0.64. These Walsh products are distinct orthonormal functions of the fair signs. Their number is \(N^2/2+O(N)\), so Parseval gives \(\sigma^2\ge 0.64^2/2>0.20\).

The Gaussian fluctuation and its positive variance are thus proved for the uniform chamber law. Neither the covariance nor the sign of a particular Fourier coefficient is automatically valid for actual prime gaps.

## A usable second-order centering

Let \(m_j=\sum_{g>h}g^jQ(g,h)\), so \(m_0=\mu\). Expanding the exact triangle placement count gives
\[
 \mathbb E R_N=\tfrac12\mu N^2+(\tfrac12\mu-m_1)N+\tfrac12(m_2-m_1)
       +O(e^{-cN\log N}).
\]
The tail is bounded by the same dyadic return probabilities times a polynomial in g,N. Using the exact partial sums through g=8 and the short g=16,32 bounds gives \(-1.268508<\mu/2-m_1<-1.2668266\). Thus centering only by the leading quadratic yields a Gaussian with a nonzero negative limiting mean, not the centered normal.

[Exact replay of the 644 assignment check](https://github.com/eliottcassidy2000/math/blob/1c730068cab1092e94f0142dd7f2eafaedff1d09/experiments/gilbreath-uniform-chamber-walsh-variance-witness.js).
