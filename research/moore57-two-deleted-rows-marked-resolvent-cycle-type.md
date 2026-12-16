# Two deleted rows expose their matching cycle type in the spectrum

This is a conditional restriction on a degree-57 Moore completion. It starts from the [edge-rooted graph and current existence context](https://mathdiscoveries.org/results/moore-graph-57), not an assumption of vertex transitivity or a group of derangements.

Fix a rooted edge uv. Its two sets of 56 other neighbors index rows and columns. A row neighbor and a column neighbor have a unique common vertex, giving all 3136 remaining vertices as grid cells. Let H be the adjacency matrix induced on those cells. Every cell has exactly one neighbor in each other row and each other column: at most one by the unique-common-neighbor law, and all 55 by its internal valency. Thus each off-diagonal row block is a permutation matrix, deranged on the common column labels. If deleting any two rows, let P be this 56-by-56 permutation between them and let lambda_1,...,lambda_55 be its eigenvalues on the zero-column-sum subspace, counting multiplicity and retaining every eigenvalue 1 other than the global constant.

Let H' be the induced graph on the surviving 54 complete rows. Its characteristic polynomial is exactly
```
(z-53) (z+1)^53 (z-7)^1507 (z+8)^1298
  * product_j [(z+1)^3 - 3(z+1) + lambda_j + lambda_j^(-1)].
```
In particular, all 165 nonstandard eigenvalues (after removing the stated fixed factors) lie in [-3,1]. Moreover the actual cycle type of P is recoverable from H' alone: apply w↦3w-w³ to each of those eigenvalues after setting w=z+1. Each lambda+lambda^(-1) occurs with thrice its original multiplicity, including repeated roots of the cubic. A real permutation has conjugate-paired eigenvalues, so this recovers the spectrum of P on column contrasts; add one eigenvalue 1 for the constant and obtain its cycle type by the traces of powers. There are corresponding direct tests such as: the number of residual eigenvalues -1 is twice the number of cycles whose lengths are divisible by four.

## Proof via the marked resolvent

Let R,C be the two grid equivalence matrices, with 1 exactly when two cells share their row or column respectively (including the diagonal). The Moore identity gives H²+H=56I+J-R-C by removing the contributions of the two boundary sets of neighbors. Split off vectors constant within each row; the quotient there is K56. Work on its orthogonal complement W', the sum of 56 copies of the standard 55-dimensional column space. On W' the subspace U constant across rows has H=-1, by the column matching law. The orthogonal complement of U in W' has H²+H=56I, hence eigenvalues 7,-8 with multiplicities 1617,1408, from dimension and trace: H has trace zero on W' because every diagonal row block is zero.

Put w=z+1 and D=(z-7)(z+8). On W' the resolvent is
`(z-H)^(-1)=[w I+H-(J_56 tensor I_55)/w]/D.`
Indeed the quadratic inverse works on U-perpendicular, and on U the correction replaces z/D by 1/w. The resolvent restricted to the two removed row-contrast spaces splits into blocks
```
D^(-1) [[w-1/w, lambda_j-1/w],
        [lambda_j^(-1)-1/w, w-1/w]]
```
using a common eigenbasis of P and its transpose. The determinant of each block is (w³-3w+lambda_j+lambda_j^(-1))/(w D²). Jacobi's complementary principal minor identity multiplies all 55 factors by det(z-H) on W', namely w^55(z-7)^1617(z+8)^1408. The 54 surviving row constants contribute the K54 factor (z-53)(z+1)^53. The cubic real-root bound is w=2 cos(theta), where w³-3w=2 cos(3 theta), and hence covers all three roots including endpoints.

The formula also works with rows and columns exchanged. It is a mandatory test for completions and identifies exactly which marked information this induced spectrum remembers. It neither proves consistency of the row matchings nor establishes existence or nonexistence. For the next interaction, the same resolvent with three removed rows contains three permutation blocks simultaneously; they need not commute.
