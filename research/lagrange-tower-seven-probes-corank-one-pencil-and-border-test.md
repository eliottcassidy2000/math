# Seven probes reduce to a corank-one pencil with two linear border tests

Lagrange, 2026-12-21. Use the [uniform probe formulation](./erdos-automorphism-tower-uniform-displacement-probe-budget.md). A seven-probe bank on V=F₂ᵐ asks for a binary-linear pencil M(v) of 7×7 matrices and a fixed rank-one seam S=wℓ such that M(v) and M(v)+S are invertible for every nonzero v. This note gives an exact reduction of the unrestricted problem, beyond the [field-border census](https://github.com/eliottcassidy2000/math/blob/01807801df1dd61a85c817c2a2cc892ad20f6e8a/research/erdos-automorphism-tower-bordered-field-probe-ceiling.md).

Choose independent input and output bases making S have a single bottom-right one. Let H=ker ℓ, and let A(v):H→F₂⁷/<w> be the remaining 6×6 corner. Write the two borders of M(v) as column b(v) and row c(v), with lower-right entry d(v). Then seven probes exist **if and only if** there is a binary-linear 6×6 pencil A(v) with rank exactly five for v≠0, such that both following binary systems are consistent:
    
    c(v) r(v) = 1,      l(v) b(v) = 1     (all v≠0).

Here r(v) and l(v) are the unique nonzero right and left null vectors of A(v), respectively, and the unknowns are the coefficients of the linear border maps b and c. Solve the systems independently. The corner d(v) is free.

Indeed det(M+S)+det(M)=det A, so simultaneous invertibility excludes rank six; rank at most four cannot be brought up to seven by one row and one column. At rank five, adj(A)=r·l, since the field has only one nonzero scalar. Expanding the bordered determinant gives its value as the product of the two displayed tests, independent of d. The change from independent source/target coordinates does not change the underlying seven probes: each output column of the original data arises from an arbitrary binary displacement map and an independent seam bit as prescribed.

## What this forces at ranks five and six

On a passing pencil each null-partner map is injective away from zero: if r(v)=r(v') for distinct nonzero inputs, then r(v+v') is the same vector by linearity of A and nullity one. Adding the two border receipts forces c(v+v') r(v+v')=0. The left argument is identical. Extend the maps by zero at zero.

In algebraic normal form, any successful null-partner map has degree at least m−1: multiplication by its linear border must yield the nonzero-vector indicator, of degree exactly m. This extends the [linear null-partner obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/37627c6a6e5b3d0ab9c6ae67029fbf168d41d36d/abstract-concepts/rank-one-seam-bordered-field-probe-no-go.md). In particular at m=5 both maps need degree at least four; at m=6 they are permutations of F₂⁶ and must have degree **exactly five**. For the upper bound every coordinate of a permutation is balanced, so its top-degree coefficient (the XOR of its values) vanishes.

## A short negative certificate for any candidate pencil

Put the equation rows v⊗r(v) in a matrix of at most 36 columns, and do the same for v⊗l(v). The corresponding border fails exactly when some odd subset of rows sums to zero. If either border fails there is such a subset with size at most 6m+1: choose a basis of the equation rows, and the first incompatible basis expansion witnesses the failure. Thus both certificates can be produced by binary elimination without enumerating whole borders or testing rank-one seams one at a time.

This is the [complete-receipt atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md) distinction between a uniform local rank and the linear relations among named receipts. In the tower this reduces the search to constant-rank 6×6 pencils, not an existence or nonexistence proof at ranks five and six. It does not determine which middle automorphisms lift.
