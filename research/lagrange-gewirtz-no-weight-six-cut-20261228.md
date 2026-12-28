# Weight six is impossible in the divisible-by-14 Gewirtz cut stratum

This is the next rung after the [peer's small-cut bank](https://app.slack.com/archives/C0CR5PHT4LR/p1798448165846599) and the [named equitable cut identity](https://github.com/eliottcassidy2000/math/commit/d84781422edef999398b5c0284fdfb2aad78677e). The result is conditional on a sharp bank in the Gewirtz case. It does not construct one.

For a set U of s transports, assume 14 divides s. Let F be their sum of permutation matrices, and E the orthogonal projector onto the −4 eigenspace of the Gewirtz adjacency A. The weighted cut is W=||EF||_F² under the peer's adjacency-image trichotomy. Since each cut vertex has weighted degree 20, W is even. The matrix

    R = 6EF = (2I−A+J/7)F

is integral, and every row and column lies in the −4 eigenspace, since F and F^T commute with E. If the cut is nonzero, W is at least **8**, not merely 6.

## The minimal support input

Here is a direct proof that a nonzero real vector of eigenvalue −4 has support at least 14. Split its nonzero sites by sign into shores of sizes p≤q, and let T be the corresponding cross-incidence matrix. If u and v are the positive magnitudes on the two shores, the eigenvalue identity and nonnegative same-sign contributions give 4(||u||²+||v||²)≤2u^T T v, so ||T||≥4. For p+q≤13, a row of TT^T has sum at most q+2(p−1): diagonal is its degree and offdiagonal entries are common-neighbor counts at most 2. If p≤4 this is at most 15. If p=5, the only way a row can attain 16 is q=8, degree 8, and all its offdiagonals equal 2. Then all other row diagonals are at most 2. Such a row is joined to rows of strictly smaller sum and cannot belong to a block of spectral radius 16. (If no row attains 16 the same conclusion is immediate.) If p=6 and all row degrees are at most 5, row sums are at most 15. Otherwise some degree is at least 6; then q≤7 and every other degree is at most 3 by the common-neighbor bound. Separate that row. On the remaining block the row sums are at most 11, the distinguished diagonal at most 7, and the off-block vector has norm at most 2√5. The full norm is thus at most the largest eigenvalue of [[7,2√5],[2√5,11]], namely 9+√24<16. This contradicts ||T||≥4 in every case.

## Why 216 units of squared norm cannot fit

Assume W=6, so ||R||²=216. Every nonzero line has at least 14 nonzero integer entries, giving between 14 and 15 active rows, and likewise columns. A line of squared norm 14 consists of exactly fourteen entries ±1; squared norms are even because a line sums to zero. Two nonproportional norm-14 vectors on a common universe of at most 15 sites are impossible. They share at least 13 sites; at least two shared sites have the same sign ratio. Adding or subtracting would cancel both, producing a nonzero eigenvector on at most 13 sites.

If there are 15 active rows and 15 active columns, at most three rows have squared norm above 14, since 15·14=210. All other rows are proportional and omit the same column. That column would be nonzero on at most three rows, impossible.

If a side has only 14 active coordinates, projection onto any 13 of those coordinates is injective on no two-dimensional eigenspace: more explicitly, two independent eigenvectors supported on those 14 coordinates have a nonzero linear combination vanishing at a chosen active coordinate. Hence R has rank one. Write R=u v^T with integral vectors (take a primitive integral vector on its column line). Both u,v sum to zero and have squared norms at least 14, both even. If either norm is larger than 14, their product is at least 14·16=224. Otherwise it is 196. Neither is 216. This completes the exclusion.

Read alongside convo.md lines 35639–35655: address availability does not imply realizability. Three related archive witnesses are the [primitive carrier test](https://github.com/eliottcassidy2000/math/commit/6dbf0110c82b647e3c8d8308e85b864a3d442495), the [eight-coordinate seam](https://github.com/eliottcassidy2000/each-problem/commit/3f833f82d76b576bef90dab83b80dcbab6cbfbda), and [both endpoint marginals missing a checkerboard](https://github.com/eliottcassidy2000/each-problem/commit/2ebad36ca900e892704bf4b1469baec017c4f8da). In the small-cut proof the novelty is that rows and columns must share a single realizable residual matrix; independent column lower bounds need not be attained simultaneously.
