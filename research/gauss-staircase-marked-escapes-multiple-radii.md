# Marked escapes repel across unequal radii by a clipped exponent

Extend [Cauchy's marked-exit conditioning law](https://github.com/eliottcassidy2000/math/blob/686c61e49cc9945bfb51ccbb1efeea3230322d66/research/cauchy-staircase-marked-escapes-repel-additional-exits.md). In the fixed-active reciprocal projection law, condition on m distinct marked inactive sites f, with min |f|→∞, but impose **no common radius** on the marks. Ask for p further exits beyond S→∞. If each |f| has scale S^(β_f+o(1)), the probability is
```
S^(−p(p+2) − 2p Σ_f min(β_f,1) + o(1)).
```
Thus a mark at S^β with 0<β<1 repels the future exit by exactly 2β powers per new column, while marks at or beyond the testing radius have the full 2-power cost. The statement also has a uniform equivalent below, which works when the scales have no power-law representation, when marked inverse locations collide, and when some marks lie within the test region.

## Formula

Put θ_f=S/f and define
```
T = ∏_f (1+|θ_f|),              q_S(y) = ∏_f [(y−θ_f)/(1+|θ_f|)],
H_uv = (1/2) ∫_(−1)^1 y^(u+v) q_S(y)^2 dy,      1≤u,v≤p .
```
Keep C, k=n−m, and the fixed active Gram matrices G_d from Cauchy's source. Uniformly over the relative positions of the marks, the probability of at least p further exits is asymptotic to
```
S^(−p(2m+p+2)) T^(2p) · C^p det(G_(k−p)) det(H)/det(G_k).
```
Conditional on exactly p further exits, the scaled inverse positions approach the density proportional to squared Vandermonde times ∏ y_i² q_S(y_i)², in the sense of weak asymptotic comparison to this possibly varying density. If |θ_f|→∞, that mark's normalized factor tends to a nonzero constant, so it leaves no root in the limiting location density; its repulsion has already been paid by the factor T.

## Proof

In the Palm basis b_l(j)=sqrt(C)Q(j)j^l/P(j) with Q=∏(1−j/f), the same Gram calculation applies for every finite tuple. At y=S/j and in descending basis order the value is
```
b_(k−u)(j) = sqrt(C) S^(−(m+u+1)) y^(u+1) T q_S(y) (1+O_A(S^−1)).
```
The polynomial factors (y−θ)/(1+|θ|) range in a compact set of affine functions on [−1,1], whose closure adds only the constants ±1 and never the zero function. Products therefore range in a compact set of **nonzero** polynomials. The Riemann-sum estimate for the far Gram is uniform on that compact family, and det H is bounded below by a positive constant: a nonzero polynomial multiplier gives positive mass on an interval. The near Gram converges by min |f|→∞. Applying the dominant complementary minor as in the source gives the stated factorial moment and the weighted Riemann sum for the location density. The ratio of the next factorial moment to this one is O(T² S^(−2m−2p−3))=o(1), since T=O(S^m) for these marks. Thus probability and factorial moment have the same equivalent. Taking logarithms yields the clipped exponent.

This separates the pointwise [multiscale charge product](https://github.com/eliottcassidy2000/math/blob/8cf6cf9db02dfb7a6caeecd20790ae0c376729db/research/cauchy-staircase-multiscale-charge-tree.md) from the integrated [far-seam tail](https://github.com/eliottcassidy2000/math/blob/9d3fc03f17aa1cb5513c67069ccb2c9a2ed6cede/research/gauss-staircase-reciprocal-joint-tail-exponents.md) and [finite Palm moments](https://github.com/eliottcassidy2000/math/blob/caf52755998d06ed0f2f42fd9717eb8c20da6539/research/nemenyi-staircase-finite-escape-moment-horizon.md). It concerns the fixed-active local cofactor model, not an adaptive optimum or a prime-spacing theorem.
