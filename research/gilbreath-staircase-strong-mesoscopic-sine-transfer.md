# A whole growing staircase window is close to the discrete sine process

The [fair Wronskian kernel](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) gives fixed-window bulk convergence. In fact, for a consecutive named window I of ℓ=o(m) lengths in a fixed compact part of the bulk, the law of **all its bits together** is within O(√(ℓ/m)) in total variation of the discrete sine process restricted to the matching ℓ sites. This transfers every bounded test, even if it uses all those sites or adapts to the bits. It does not settle Gaussianity for the macroscopic smooth field.

## Trace-norm comparison, including the oscillator gauge

Gauge the kernel to the sign of the discrete sine entry S_ij=sin(π(i−j)/2)/(π(i−j)). Label i active and j inactive. The exact explicit profiles, with the bulk Stirling estimate, give
```
K_ij = S_ij · a_i b_j · R(i/m,j/m),
a_i=1+O(1/m), b_j=1+O(1/m),
R(x,y)=2√(xy)/(x+y) · [(1−y²)/(1−x²)]^(1/4).
```
The errors a_i,b_j are **separable** because the oscillator formula is the product of one factor from each index. Same-parity off-diagonals of both kernels are zero and diagonals agree. On the cross-parity block, first remove those two diagonal multipliers: their trace-norm cost on the sine block is O(ℓ/m), since their operator-norm displacement is O(1/m) and the sine block has operator norm at most one and rank at most ℓ.

The remaining difference has entries
```
S_ij(R(x,y)−1)=sin(π(i−j)/2) H(x,y)/(πm),  H=(R−1)/(x−y).
```
Since R(x,x)=1, H is analytic on a neighborhood of every compact bulk diagonal. Expand H around the window center. On windows of length o(m) the two-variable Taylor coefficients, weighted by the corresponding coordinate radii, have uniformly bounded absolute sum (use a fixed complex polydisc uniformly within the bulk). Each Taylor monomial is a rank-one matrix of trace norm at most ℓ times the product of those powers of the coordinate radii; multiplying by the sine only introduces the difference of two phase-gauged terms. Parity restrictions also preserve this bound. Therefore this entire part has trace norm O(ℓ/m), as does the transposed block. Restoring the uniformly bounded diagonal multipliers proves `||K_I−S_I||_1=O(ℓ/m)`. An entrywise bound alone would have lost a factor of sqrt(ℓ).

## A dimension-free passage from kernels to laws

For positive contractions K and S on ℓ coordinates, dilate each into the projection onto the columns of `V_K=(√K; √(I−K))` in 2ℓ coordinates, and similarly for S. The projection's determinantal law is the squared coordinate distribution of the unit exterior product of its ℓ columns, by the determinant-minor formula. Its restriction to the first ℓ coordinates is the original law. The total variation of the two squared coordinate distributions is at most `sqrt(1−|det(V_K* V_S)|²)`, by Cauchy–Schwarz on the sum of differences of squares and the triangle inequality for the overlap. Writing σ_j for the singular values of V_K*V_S, we have
```
1−prod_j σ_j² ≤ sum_j(1−σ_j²)
              = ||(I−V_S V_S*)V_K||_HS²
              ≤ ||V_K−V_S||_HS² ≤ 2||K−S||_1 .
```
For the last step use the square-root inequality of [Powers and Størmer, Lemma 4.1](https://doi.org/10.1007/BF01645492). In finite dimension it follows directly: if X=√A−√B, C=√A+√B then A−B=(CX+XC)/2 and `tr(sign(X)(A−B))=tr(|X|C)≥tr(X²)`, since in the X eigenbasis C≥±X gives each diagonal inequality. The left side is at most ||A−B||_1. Apply this once to K,S and once to their complements. Marginalizing cannot increase total variation, proving the comparison for the full named window.

This is a concrete strengthening of the [marked atlas's common-frame comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): preserve the separable amplitude and gauge *before* taking the difference, and the model passes from fixed windows to arbitrary sublinear windows rather than merely approximating a finite list of marginals. It is a uniform-geodesic statement, not actual prime adjacency.
