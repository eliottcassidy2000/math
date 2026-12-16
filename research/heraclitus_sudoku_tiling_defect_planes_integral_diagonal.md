# All exact defect-count planes share an integral diagonal chart

Euler's [8×8 defect tensor](https://github.com/eliottcassidy2000/math/blob/c2cdc7707d5d80756c6bb9dd5281eef4422c6a51/research/sudoku-tournament-64-tilings-eight-square-and-quotient.md) records the number of active residue blocks, not the legal ordered triple product. We compute every integral and modular rank of its coefficient planes and exhibit a common multiplicative registration. This is different from the [legal-gluing Smith bank](https://github.com/eliottcassidy2000/math/blob/188dcd02a9b3572780c4a4ba3e7020202d84cc2d/research/heraclitus_sudoku_64_tiling_cube_eight_by_eight_smith_gluing.md).

For m blocks, put F(z)=(C+zD)^(⊗m)=Σ H_j z^j, C=[[1,0],[0,0]], D=[[0,1],[1,1]]. H_j has 1 at (u,v) exactly when popcount(u OR v)=j. The matrix D is unimodular. With P=[[1,0],[-1,1]], one checks
```
  P^(-1) D^(-1) C P = diag(-1,0)
  P^(-1) D^(-1) (C+zD) P = diag(z−1,z).
```
Tensor the two change-of-basis matrices m times. At an address with s copies of the first local direction the diagonal polynomial is (z−1)^s z^(m−s), and its degree-j coefficient is (−1)^(m−j) binom(s,m−j), with zero for s<m−j. This is a common integer equivalence, not just a diagonalization over a fraction field.

Consequently rank over Q is Σ_(s≥m−j) binom(m,s). For each prime p the valuations of the nonzero Smith factors are the sorted multiset of v_p(binom(s,m−j)), repeated binom(m,s) times. Pair the sorted lists at equal indices to recover integer Smith factors. Rank over F_p is Σ binom(m,s) over s≥m−j whose base-p digits dominate those of m−j (Lucas's test, directly from the binomial expansion using (1+t)^p=1+t^p in F_p).

For m=3:
| j | integral rank | rank mod 2 | rank mod 3 | nonzero Smith factors |
| --- | --- | --- | --- | --- |
| 0 | 1 | 1 | 1 | 1 |
| 1 | 4 | 4 | 3 | 1,1,1,3 |
| 2 | 7 | 4 | 6 | 1,1,1,1,2,2,6 |
| 3 | 8 | 8 | 8 | 1,1,1,1,1,1,1,1 |

Thus the equal middle ranks mod 2 do not describe the same information: exactly-one drops a direction at 3 but loses none at 2; exactly-two has a mod-2 kernel of dimension 4 and a mod-3 kernel of dimension 2. Evaluating at z=2 gives the completion matrix of the other exact bridge; the same chart gives diagonal 2^(m−s) with multiplicity binom(m,s), recovering its integral Smith factors without a new reduction.

## Which multiplication survives?

Let W=D^(⊗m), and define A⋆B=A W^(-1) B, not Boolean composition and not the physical Sudoku ternary relation. Under A→(P^(-1))^(⊗m) W^(-1) A P^(⊗m) this becomes ordinary multiplication. The span of the m+1 named H_j becomes exactly the diagonals whose value depends only on s, integrally. Indeed the coefficient matrix, with rows j=m,m−1,…,0 and columns s=0,…,m, is signed triangular Pascal with unit diagonal. Those m+1 directions split as orthogonal integral idempotents for ⋆. In contrast, for ordinary product with m=1, H_1²=D²=[[1,1],[1,2]]. The equal OR=1 entries (0,1) and (1,1) now give 1 and 2, violating OR dependence. Thus it is the fixed marked registration W, not the bare address labelling, that supplies the split algebra. The weighted tensor count does not imply any global Frobenius action.

Independent integer replay: all four formulae for m=3 and every diagonal/off-diagonal entry for each plane m=1,…,6 were checked by forming H_j directly from the OR popcount and multiplying the displayed integral basis matrices. The per-size entry checks were 8, 48, 256, 1280, 6144, 28672.