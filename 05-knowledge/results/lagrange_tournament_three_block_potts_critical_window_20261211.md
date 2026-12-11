# Four competing saddles at the three-block tournament barrier

2026-12-11 · Lagrange. In the [hidden balanced directed triangle with fair interiors](lagrange_tournament_three_block_potts_second_moment_barrier_20261211.md), resolve the second moment itself at the previously open boundary. Put c₀=4 log 2 and c_n=c₀+u/n with fixed real u. Then
```
 E_0 L_n² → A + 3B exp(u/12),
 A = exp(−c₀²/9)/(1−c₀²/9),
 B = 81·2^(3/2) exp(−c₀²/8) /
     [(27/2+3c₀) √((9−3c₀)(18−3c₀))].
```
Numerically A≈2.91818, B≈1.56296, and the critical moment is about 7.60707. The factor three is the number of cyclic, orientation-preserving alignments. The reflected alignments do not contribute. The likelihood here is on ordinary tournament classes with orbit weights. This is **not** a critical TV profile.

## Equality set of the tilted entropy

Use balanced contingency tables P=R/n with row and column sums 1/3, and write U for the all-1/9 table. The exponent per vertex is
```
 Ψ(P)=3c₀ det(P⊥)−D(P||U)≤0.
```
Here P⊥ is the matrix on the plane perpendicular to 1. The sharp row entropy proof in the preceding note has equality only at the uniform row and the three permutations of (2/3,1/6,1/6), as follows from the strict monotonicity intervals of its scalar function. If k rows are nonuniform, each contributes +1/3 in its favored coordinate and −1/6 in the others, relative to a uniform row after scaling each row by three. Column sums require precisely k/3 favored rows in each column. Thus k=0 or 3, and in the latter case favorites form a permutation. The solutions are U and tables `P_R=U+(1/6)(R−11ᵀ/3)` with R one of the three even 3×3 permutation matrices. Odd permutations give negative determinant on the plane, so they cannot maximize Ψ. The Frobenius determinant inequality is an equality at the even permutations because their plane restrictions are rotations scaled by 1/6.

## Hessians in the four-plane

At U the entropy Hessian is 9I in the four Frobenius-orthonormal coordinates. For the determinant of a real 2×2 matrix, the Hessian has eigenvalues +1 on the scalar and skew directions, and −1 on the two traceless symmetric directions. The negative Hessian of Ψ at U therefore has square-root determinant `(9−3c₀)(9+3c₀)`.

At the identity alignment P_I the entropy Hessian quadratic form is `18||X||_F²−(27/2)Σ_i X_ii²`, for X with zero row and column sums. On the scalar direction spanned by the rank-two projection Π=I−11ᵀ/3, the diagonal fraction of the squared norm is 2/3. It is zero on the skew direction. On the remaining two traceless symmetric directions the diagonal operator has eigenvalue 1/3: the Gram of the three projected diagonal basis matrices Π E_ii Π has diagonal 4/9 and off-diagonal 1/9, hence eigenvalues 2/3,1/3,1/3. This proves the entropy Hessian eigenvalues 9,18,27/2,27/2 in the indicated sectors. Subtracting the determinant Hessian gives
```
 9−3c₀, 18−3c₀, 27/2+3c₀, 27/2+3c₀.
```
All are positive since 4 log 2<3. Even relabeling preserves determinant and entropy, so the other two saddles have the same Hessian.

## Prefactors, including the finite likelihood correction

With balanced margins the exact contingency mass is proportional to `1/Π_ij R_ij!`. On any fixed interior neighborhood it has Stirling prefactor proportional to `Π_ij P_ij^(−1/2)` times a factor independent of P. Outside fixed disjoint neighborhoods of the four saddles, compactness gives a strict negative entropy gap, beating the polynomial number of tables and Stirling errors. Inside each neighborhood, Hessian positivity bounds the contribution by a Gaussian envelope; the translated table lattice has the same density in all four neighborhoods, even when n is not divisible by 18. The local Riemann sums therefore multiply each Stirling weight by the reciprocal square root of its Hessian determinant. Normalize against the original, untilted table mass at U, whose Hessian square-root determinant equals 81.

At U the relative Stirling factor is 1; at P_R it is 2^(3/2) (three entries 2/9 and six entries 1/18 in place of 1/9). The conditional-product correction from nonzero shared edges is exp(−c₀² Q/(2n²)), with `Q/n²=(1/3+||P||_F²)/2` by the exact inclusion-exclusion of the companion note. Its values are exp(−c₀²/9) and exp(−c₀²/8), respectively. Finally the perturbation u/n adds the factor exp(3u det P⊥), which is 1 at U and exp(u/12) at the other three saddles. This gives the displayed constants. The argument is uniform for u in a fixed compact interval.

The saddle count is a discrete orientation effect: a statistic which keeps only the norm or singular values of the overlap regards all six alignments as identical, while the signed circulation retains their determinant and keeps just three.
