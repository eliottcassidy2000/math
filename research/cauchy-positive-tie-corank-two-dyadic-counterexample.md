# Corank two is sharp for the signed-lift rank filter

This is a finite dyadic comparison example, not a Moore-depth construction. It extends [Shannon's one-matrix circuit reduction](https://github.com/eliottcassidy2000/math/blob/da521f6e94b4e69e42dd62b9025615dc8bf86497/research/shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md) and identifies the exact frontier of [Erdős's corank-one shortcut](https://github.com/eliottcassidy2000/math/blob/8c322c93f32b5a95517a639b1f714417f23ea977/research/erdos-positive-tie-corank-one-circuit-test.md). At corank two, passing **all** signed lifts and having a nonzero semidefinite exposure does not suffice. Four positive comparisons suffice for a counterexample, and the construction extends to every circuit dimension r≥3.

## Explicit four comparisons
Use W=R³⊕Rh and let z_1,z_2,z_3 be the coordinate vectors, z_4=−z_1−z_2−z_3. Set n=(1,2,4), let [n]_× act by cross product, and use columns k_1,k_2,k_3 of the matrix M below; k_4=0:
```
M = n n^T + [n]_× = [[1,−2,6],[6,4,7],[2,9,16]].
v_i=(h+k_i+z_i)/2,   w_i=(h+k_i−z_i)/2.
```
The true Gram has H(h,h)=1 and kills the first three coordinates. Thus all four pairs tie at strictly positive squared length 1/4 before common rescaling.

The signed choices are z_i or h+k_i independently. With none of the latter they span the true three-dimensional kernel. For the other 15 selections, determinants of the four chosen rows in increasing nonzero mask order are
```
1,1,1,1,9,4,49,1,1,4,16,16,4,1,441.
```
Thus every other signed selection spans the entire four-dimensional space. The sole circuit coefficients are all one, so the exposing matrix is sym M=nn^T, semidefinite of corank two.

Now put A=21I−nn^T on the first three coordinates and H(h,h)=1, with no cross terms. This gives a feasible Gram of rank three rather than one: A is PSD of rank two, and AM=21[n]_× is skew, so z_i^T A k_i=0 for each of the first three ties; the fourth has k_4=0. The exposure cannot see the two directions in n-perp, which survive **jointly**. No rank-one A survives: more generally, if a PSD competitor has A=uu^T nonzero, its cross term x lies in span(u). For all i with z_i·u nonzero, the tie equation forces k_i·u to a single constant (using the convention h coefficient 1). Choose h+k_i at those indices and z_i elsewhere. The resulting columns lie in a hyperplane cutting the true kernel improperly, contradicting the signed-lift test. This also gives the corank-one proof when exposure restricts A to a line.

For literal dyadic participant lists take the basis of five-reference weight differences e_j−e_5, j=1,…,4, as z_1,z_2,z_3,h. Use the common subject list (4,3,3,3,3)/16 and add v_i/256 and w_i/256, respectively, to make the two alternatives. Every entry stays nonnegative (the largest absolute coefficient change in any coordinate is below 1/16), the lists sum to one, and common scaling does not change any rank or sign check. This realizes actual positive dyadic ties, not merely an abstract signed matrix.

## Padding to all r≥3
Replace M by diag(M,I_(r−3)), use r basis z vectors plus their negative sum, and use the same formulas. The symmetric exposure is still PSD with corank two. The failing Gram uses diag(A,0) plus h squared length one. For the signed tests, let S be the basis indices changed to h+k_i. If the final index changes too, subtract its h row; the determinant is, up to row-order sign, the principal minor det(M_S) (empty minor 1). If the final stays a z row and S is nonempty, expansion gives, up to sign, det(M_S)·1^T M_S^{-1}1. The displayed 15 determinants verify that each of these scalar factors is positive for every nonempty S in the original block. Appending identity coordinates leaves the principal minors positive and adds their number to 1^T M_S^{-1}1. The no-change case spans the kernel directly. Smaller dyadic common rescalings realize each padded chart using r+2 references.

**Mechanism transfer.** A scalar signed test detects every rank-one Gram escape, but not every mixed escape. The two-dimensional surviving block is held together by a skew operator: diagonal tests vanish although the positive Gram is nonzero. This separates the signed-budget boundary in the [paper's dyadic comparison setting](https://hexagonmath.org/pdf/2612.05419v1) from the full PSD rank test; it does not settle the depth-six Moore tie count. The archived [K3 quotient transfer](https://github.com/eliottcassidy2000/math/blob/8a85ce03fc439e5b88e43846f45e4c27c0673376/05-knowledge/results/session60_six_seven_geometry_20261025/deck-k3/HODGE_DECOMPOSITION.md) is a distinct example where diagonal or per-character evidence does not determine the stronger integral problem. Here the obstruction is an explicit finite Gram matrix, not an inference about arithmetic descent.
