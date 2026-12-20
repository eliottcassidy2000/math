# The full binary tournament-rank distribution from quadratic subspaces

The [one-cross Witt-index law](./euler-binary-idempotent-one-cross-witt-rank.md) gives the minimum rank for unit-diagonal binary tournament matrices. The same form gives the **entire labelled rank histogram**, with no enumeration of tournament arrows.

Let S_j count the j-dimensional totally singular subspaces for q(x)=wt(x)(wt(x)+1)/2 on F₂^m, and let N_k count the tournament matrices with nullity exactly k. Then
```
sum_{k≥j} [k choose j]_2 N_k = S_j · 2^binom(m−j,2).
```
Here the bracket is a Gaussian binomial. For a fixed singular j-subspace K, count representing matrices M whose right kernel contains K. In a basis starting with K, all columns of K are zero, hence their corresponding cross-row entries are forced by the polar form. In the remaining square block the diagonal and symmetric pair sums are fixed; each off-diagonal pair contributes one free bit. Summing over K proves the identity. It is unit triangular, so exact nullity counts follow by descending subtraction. At the minimum rank r=m−w(q), the number of matrices is exactly S_w·2^binom(r,2).

For completeness one can compute S_j with only these three formulas:
* In even nondegenerate dimension m, let ε be the sign (split +, nonsplit −) of the quadratic Gauss sum. The number of nonzero singular vectors is Z(m,ε)=2^(m−1)+ε·2^(m/2−1)−1. Choose l successive singular independent vectors; after an l-dimensional singular span U has been chosen, its perpendicular quotient has dimension m−2l and unchanged ε, so there are 2^l·Z(m−2l,ε) choices for the next vector. Divide the product by the number ∏_{l=0}^{j−1}(2^j−2^l) of ordered bases of U of dimension j. Stop with zero whenever the Witt index is exceeded. Removing a hyperbolic plane preserves ε and yields the stated quotient type.
* In odd dimension m=2h+1 with singular polar radical, reduce to the even nondegenerate quotient: S_j=2^j·S'_j+S'_(j−1). A subspace either avoids the radical and is the graph of one of 2^j lifts, or contains the radical and is the full preimage of a (j−1)-subspace.
* In odd dimension m=2h+1 with nonsingular polar radical, every symplectic isotropic subspace of the quotient has one singular lift. The same ordered-basis product uses 2^l·(2^(2h−2l)−1) as its next-vector count. The singular lift is unique pointwise and linear because the polar form vanishes on the subspace.

## The seven- and eight-vertex cutoffs have different kernel counts

At m=7 the radical is singular and the six-dimensional quotient is split. Its number of maximal singular spaces is 2·(2+1)·(4+1)=30 by the product above. At m=8 the nondegenerate form is split and the number is 2·3·5·9=270. Thus the minimum-rank tournament matrices number **240 at size seven** (30·2³) and **17,280 at size eight** (270·2⁶). These are counts of matrices on fixed labels; no identification with a switching orbit is assumed merely from a matching number.

## Structural identification at seven: not just a numerical coincidence

Over F₂, represent P in the cyclic Paley labeling. Every row of the 7-by-7 unit-diagonal matrix M is the shift of the indicator of {0,1,2,4}. Its polynomial is 1+z+z²+z⁴. Since (1+z+z²+z⁴)(1+z+z³)=1+z⁷, this polynomial has gcd of degree four with z⁷−1 over F₂. The cyclic matrix therefore has rank three. Simultaneous vertex relabeling preserves rank, and the oriented Paley orbit has 240 distinct labelled words (equivalently, relabeling stabilizer order 21). Since the Witt count is also 240, **the rank-three matrices on seven vertices are exactly the labelled Paley torus boards**. Their kernels are the 30 maximal singular four-spaces; each is the radical line plus one of the 30 maximal singular three-spaces of the split quotient. Every kernel supports exactly eight oriented Paley boards.
