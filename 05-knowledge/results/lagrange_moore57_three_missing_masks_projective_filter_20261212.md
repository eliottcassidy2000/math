# Completing the last three Moore grid masks: a three-cut and a binary projective filter

After four disjoint saturated masks through a fixed edge in a hypothetical Moore-57 graph, the 1,344 residual cells admit three more masks **iff** their induced graph has a 3-cut of size **12,096**. No balance constraints are needed in that optimization. The binary relaxation is an exact finite-geometric test: find a **full-support two-dimensional subcode** of a single restricted binary kernel. The ternary relaxation is one linear equation and one coordinatewise-square equation. These tests extend [Erdős's five-mask cut](https://github.com/eliottcassidy2000/math/commit/f9b3f852322906e9413215bd4f5b8ce76f14c9d5) by one sheet. No masks or Moore-57 graph are asserted to exist.

## Exact cut threshold

Use full adjacency A, M=A+8I, and e,p for the indicators of the full grid and the two neighbor banks. Set w=9e+8p. Every full mask B is a zero-one vector with M1_B=w, by the saturation contact equations. The residual-cell set H after four full masks has 1,344 cells, degree 19 in its induced graph (each old mask removes nine neighbors), and M1_H=3w. For any three-way partition of H into indicators b_i, put s_i=b_i−1_H/3. Since M is positive semidefinite and the s_i sum to zero,

    sum s_iᵀ M s_i = 2(12096−cut).

Indeed sum b_iᵀ M b_i=27|H|−2cut; subtract 1_Hᵀ M1_H/3=9|H|. Equality holds exactly when every Ms_i vanishes, equivalently Mb_i=w. The boundary rows then give eight cells of each part per grid row and column and the internal rows give degree one in each part. Adjoining the retained edge completes the masks.

Let Delta be the deficit from 12,096. The full equation M²=15M+J gives the exact defect identity

    sum_i ||Mb_i−w||² = 30 Delta + sum_i (|B_i|−448)².

Thus this objective controls all full-graph contact rows, not just the three-color counts on H.

## Binary and ternary tests

Let C be the kernel of the full-column-restricted matrix M[:,H] over F_2 (here M=A mod 2). The affine mask condition is Mb_i=w mod 2. Because M1_H=3w, the complement of each b_i is in C. For a partition set u=1_H+b_1 and v=1_H+b_2 over F_2. Their coordinate pairs are the three nonzero vectors of F_2². Conversely any two-dimensional subspace of C whose union of supports is H labels every site by a nonzero coordinate pair, giving a partition into three affine candidates. No label choices are lost: changing the basis of the two-plane merely permutes the three color classes. Here 1_H is not in C because w is nonzero mod 2, so a two-plane with full support cannot give an empty color by covering H with one constant codeword.

Equivalently in dimension d=dim C, list the nonzero projective evaluation columns of any generator matrix. A parity partition exists exactly when a codimension-two subspace of the d-dimensional dual space contains none of those columns; a site with zero evaluation column rules out a partition. In dimension two a passing instance gives just one unordered partition. In dimension three the exact number is the number of missing points of the seven-point projective plane, provided there is no zero column. This is a finite cover test, not a replacement for the integer contact checks.

For F_3 encode the three colors by c_i in {0,1,−1}, supported in H. The full mod-3 relaxation is exactly

    Mc=0,       M(c squared entrywise)=2w   (mod 3).

To see the reverse direction, with c=±1 on two classes, b_+ and b_− are (c²+c)/2 and (c²−c)/2 over F_3 and the third part is 1_H−c². On the bank rows the right side of the square equation is nonzero mod 3, so replacing the full matrix by the internal 19-regular adjacency loses a real constraint.

Finally, on any partition passing the parity test, each defect entry and each size imbalance is even (sum the 56 row-bank equations), so the energy identity forces Delta even. Passing the ternary test likewise makes each divisible by three and gives Delta divisible by three. A partition passing both has either an exact cut or cut at most **12,090**. None of these tests settle whether a qualifying boundary exists.
