# Two lock targets on one completion: a joint obstruction law

**PROVED for the ordinary finite lattice-lock model.** Extend the [residual graph law](https://github.com/eliottcassidy2000/math/blob/b0fcba609a271872c4a6a5c47c207f1ba9ae0340/research/absolute-shtuka-nested-lattice-completion-obstruction-module.md) and [one-target Smith recursion](https://github.com/eliottcassidy2000/math/blob/1c2d1ad308aec0266c84934d2c762babeb389aab/research/cauchy-absolute-shtuka-uniform-lock-penalty-random-smith-recursion.md). Two later marked targets use the same uniform first completion, the same weak embedding, and potentially different prescribed transverse maps. The targets' individual Smith distributions can agree exactly while their joint costs differ.

## Finite quotient: exact paired submodule law

Let M be the deep quotient and b_j the weak Smith valuations. Let Q_j=π^(b_j)M. Relative to the first later target, the residual columns X_j are independent uniform on c_j+Q_j. Relative to the second the same columns are X_j+δ_j, where δ_j is the difference of the two named target maps on the j-th weak generator. Put I=⟨X_j⟩ and I'=⟨X_j+δ_j⟩. For fixed submodules H,K,
```
P(I⊂H, I'⊂K)
 = product_j |(c_j+Q_j) ∩ H ∩ (K−δ_j)| / |Q_j|.
```
These intersections are empty or translates of Q_j∩H∩K. When Q_j=M the condition is just δ_j∈H+K, and each nonzero factor is |H∩K|/|M|. Double finite Möbius inversion gives the joint law of I,I', and hence the two repair lengths. This is not a product of marginal laws: the same random variable must meet both target constraints.

## One residue digit and a rank-one target change

Let A be a uniform m-by-n matrix over F_q and let Δ=u vᵀ with u,v nonzero. Here the costs are ranks of A and A+Δ. Conditional on rank(A)=r, set
```
a=(q^r−1)/(q^m−1),  b=(q^r−1)/(q^n−1).
P(rank(A+Δ)=r+1 | r) = (1−a)(1−b).
P(rank(A+Δ)=r−1 | r) = a b · q^(r−1)/(q^r−1)   (zero for r=0).
```
All remaining mass stays at r. To prove this, independently choose the uniform row and column subspaces of A, then a uniform isomorphism from the domain modulo its kernel to its column space. The probabilities that u and v lie in the respective two spaces are a and b. If both lie outside, choose a domain vector in ker A on which v is nonzero, producing the new column u; the image still contains the old column space because this vector lets us cancel the added term. Rank rises by one. If exactly one lies outside, rank is unchanged: if u lies inside but v does not, restrict A to ker v and its image is still the old image; the transposed argument gives the other case. If both lie inside, reduce to the rank-r invertible block. The determinant drops precisely when vᵀA⁻¹u=−1, and in that case the rank drops by exactly one. A⁻¹u is uniform among nonzero quotient vectors; a nonzero functional takes value −1 on q^(r−1) of them.

Multiplying by the ordinary rank probabilities gives the complete joint law. For m=n=2 over F₂ its table of counts out of 16 is
```
0 1 0
1 4 4
0 4 2
```
in rank order 0,1,2. The marginals are (1,9,6)/16 regardless of Δ. But the probability of two full costs is 3/8 for identical targets and only 1/8 for this rank-one change; independently sampling two completions instead would give 9/64. In this example the paired cost correlation is 7/87. At m=n=1 over F₂ and Δ nonzero it is −1. Thus even the sign and strength of paired dependence are not determined by the one-target law alone.

For an exact replay, binary row reduction gives at m=n=3 the nonzero paired counts 1,12,36,162,96,72 in the upper triangular entries (0,1),(1,1),(1,2),(2,2),(2,3),(3,3); symmetry supplies the lower triangle. This is shared ordinary lattice cost, not a statement about Frobenius-compatible completions or absolute shtuka gluing.
