# One marked deletion makes the Ferrers cycle spectrum invertible

The [Ferrers sentinel Gram formula](https://github.com/eliottcassidy2000/math/blob/2bc66772ca26695647d9de1cb47338f334190c37/research/pollock-sentinel-cycle-polynomial-positive-min-kernel.md) counts odd cycles exactly but admits distinct Ferrers shapes with the same whole polynomial. Write P(t) for that cycle polynomial. Mark a single **shortest nonempty row**, and let P_-(t) be the cycle polynomial after deleting that one named row, not its entire twin class. Then **(P,P_-) recovers every positive row length with multiplicity**. If the original shore sizes are given, it also recovers the zero rows and unused trailing columns. Without those sizes, isolated rows/columns are invisible.

## The physical deletion is a rank-one read

Compress the columns into successive groups of sizes g_i=h_i-h_(i-1)>0 for the distinct positive row lengths h_1<...<h_d (h_0=0). Let m_i be the multiplicity of row length h_i and s_i=m_i+...+m_d. The normalized column indicators give the nonzero block K of the column Gram matrix:
```
K_ij = sqrt(g_i g_j) s_max(i,j).
```
Every row of shortest positive length has exactly the column coordinates sqrt(g_1)e_1. Deleting one therefore changes K to K-g_1 e_1 e_1^T in the same compressed frame. This frame is valid even if the deletion lowers rank. The coefficient of t in P-P_- is g_1, and the determinant lemma gives
```
R(t) = e_1^T (I+tK)^(-1) e_1
     = (P(t)-P_-(t))/(t g_1 P(t)).
```

## Recover the matrix and unpack the row lengths

Factor K = D_g^(1/2) U D_m U^T D_g^(1/2), with U_ij=1 for j≥i and zero otherwise. U inverse is upper bidiagonal with superdiagonal −1. Thus J=K^(-1) is symmetric tridiagonal with strictly negative off-diagonal entries (unless d=1, where there are no off-diagonals). Its first diagonal resolvent is known:
```
W(z) = e_1^T (zI-J)^(-1) e_1 = (1-R(-z))/z.
```
For a symmetric tridiagonal matrix with diagonal a_1,... and off-diagonal b_1,..., the Schur complement gives W(z)=1/(z-a_1-b_1² W_tail(z)). Since W_tail(z)=1/z+O(z^-2), the constant and 1/z coefficients of z-1/W give a_1 and b_1². Take the negative square root, recover W_tail, and repeat. Stop at the known degree d=deg P. This independent calculation proves uniqueness without assuming unmarked spectral inversion.

Invert J to recover K. From K_(1,j)/K_(j,j)=sqrt(g_1/g_j) obtain each g_j. Then s_j=K_(j,j)/g_j; differences give m_j, and cumulative sums of g_j give h_j. The completely empty board is the degenerate case P=1 with no marked row and no positive lengths.

For example, (1,5) and (2,4) share P=1+6t+4t², but deleting a shortest row yields 1+5t and 1+4t respectively. Exact finite enumeration found no collision of the ordered pair of polynomials among 3,431 nonempty profiles with at most seven positive rows and maximum length at most seven. For replay, enumerate weakly increasing positive row lengths in that bound, compute each coefficient by summing the product of successive gaps over the corresponding subsets of rows, then repeat after dropping the first row. No floating-point eigenvalues are needed.

## Transfer ledger

- The [March same-phase stability correction](https://github.com/eliottcassidy2000/math/commit/875dc5a4dee45b7173391fa8713d07a1bef339f3) cautions against replacing an anchored statement by multivariate stability. This result uses two specific scalar polynomials, not multivariate stability.
- The [July F3/Krylov archive](https://github.com/eliottcassidy2000/math/commit/092c49a97649a00dbc8ab402dcb4f52a1613afe0) suggested a cyclic observer based at one end of a chain. Here positivity and the off-diagonal sign give the exact real reconstruction.
- The [November junction bound](https://github.com/eliottcassidy2000/math/commit/18d54278b9c1da786249c40c52fd6bfb54d76c05) suggested keeping the split seam rather than trusting the global scalar polynomial. Here the seam can be marked by one physical row deletion.

This reconstructs the sorted Ferrers shape in the uniform sentinel model. It does not recover arbitrary physical labels or extend to a mixed majority/dictator bank, and it is not a Pollock representation theorem.
