# Golden-field obstruction for every scaled orthogonal crown, not only skew

Extend [the skew golden crown theorem](nemenyi-skew-crown-golden-field-rigidity.md) to an arbitrary 5×5 real matrix A with A1=A^T1=0, zero diagonal and
[
A^TA=\lambda(I-J/5),\quad \lambda>0.
]
Thus it is a scaled isometry on the four-dimensional zero-sum space V, and the crown's twenty directed entries have equal row/column energies automatically. If all twenty entries are distinct then any real field K of definition contains √5. The skew example already shows sufficiency. This theorem concerns the full orthogonal-chart ansatz from the quartic Householder construction, not merely skew charts.

## Orientation-preserving isometry

Over R write U=A/√λ on V. If det U=1, decompose into two orthogonal real rotation planes (angle zero or π allowed). Zero diagonal yields trace U=0, hence cosθ_1+cosθ_2=0. If both cosines vanish, U is skew and the earlier Pfaffian proof forces √5∈K without needing √λ∈K. Otherwise the symmetric part is cosθ(P_E−P_F); its zero diagonal forces both plane projections to have diagonal 2/5. As before the five normalized complex coordinates on E have unit modulus and first two moments zero, hence form a regular pentagon. The rotation through its vertices acts on E and F by two harmonic rotations, and U commutes with it. Thus A is circulant up to permutation and has repeated entries.

## Orientation-reversing isometry

If det U=−1, its real spectrum consists of +1,−1 and a complex-conjugate pair; trace zero forces that pair to be +i,−i. (The all-real possibility has trace ±2 and does not occur.) Decompose A=S+T into symmetric/skew parts. On the two-plane W of real eigenvectors, S²=λI, eigenvalues ±√λ, while T=0. On the orthogonal two-plane F, S=0 and T²=−λI. Both W and F are K-rational subspaces because they are kernels of T and S within V respectively.

Diagonal S vanishes, hence for orthonormal positive/negative eigenvectors u,v of S their coordinate absolute values agree: u_i²=v_i². Let σ_i=±1 satisfy v_i=σ_i u_i where the coordinate is nonzero. This splits the support into two nonempty shores. The matrix S is zero inside either shore and rank one across them. Since its entries lie in K, factor the off-shore block over K, giving
[
S=ab^T+ba^T,
]
where a,b are nonzero K-vectors supported on different shores. They are orthogonal, both lie in V, and span W. For instance choose a nonzero column of the off-shore block as a, and recover b by dividing any nonzero row coordinate. Now S²=λI on W implies ||a||²||b||²=λ. Consequently the determinant squareclass of the metric on W equals λ.

The metric determinant squareclass on V is 5: the basis e_i−e_5 for i=1,...,4 has Gram I+J of determinant five. Orthogonal rational decomposition V=W⊕F implies det G_F has squareclass 5/λ. On F, T has determinant λ, and the bilinear form with matrix G_F T is skew-symmetric and nondegenerate over K. A 2×2 skew matrix has square determinant, but this determinant has squareclass (5/λ)λ=5. Thus √5∈K.

This treats both orientations and any rational scale λ without assuming its square root is in K. It proves the direct 4→5 scaled-orthogonal route fails rationally even if skew symmetry is abandoned. It does not classify arbitrary equal-energy matrices whose singular values are unequal, nor determine actual rough prime factors.

Three archive roots: [four-tournament staircase compression](https://github.com/eliottcassidy2000/math/commit/834df1effe025ada8468e214b50c1be2386ae2af), [rank-two reversal detection by symmetric form](https://github.com/eliottcassidy2000/math/commit/4e7575e7f320801a425036ebbdeb679f8f9d8286), [March H=9 golden spectral split](https://github.com/eliottcassidy2000/math/commit/e91bd37efe4bfe1f5f8b13631be2dbf261aedaeb). The field wall is determinant-squareclass geometry, an exact connection between the pentagonal rotation and the two-shore sign split.
