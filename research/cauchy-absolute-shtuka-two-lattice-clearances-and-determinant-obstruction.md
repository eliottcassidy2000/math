# Two lattice packets: named clearances and a determinant obstruction

The [two-lattice tree formula](https://github.com/eliottcassidy2000/math/blob/3f4f2299e62a16a47ca142f6d001d905ee7a0f2e/research/cauchy-absolute-shtuka-two-smith-lattices-rank-two-tree-density.md) extends both the [independent named-clearance count](https://github.com/eliottcassidy2000/math/blob/31c9f2da0d853670503860f32c4ac5d6374d5517/research/hardy-absolute-shtuka-marked-return-denominator-law.md) and the [single-packet determinant test](https://github.com/eliottcassidy2000/math/blob/fe4b5b381c35ff0724a75bb2fd81008d84f7bb10/research/heraclitus-marked-return-determinant-fibers-and-sign-gluing.md). The new feature is that requiring the final return to preserve *two* lattices can constrain its own determinant, even though preserving either lattice alone does not.

## Independent clearance budgets

Keep the same p-adic rank-two model and give each final preservation test its own budget h_i>=0; give each earlier overlap test j for packet i a separate budget u_ij>=0. Multiplying the respective rational block by p to that power must make it integral.

For final preservation, truncate tree ray i from depth d_i to d_i'=(d_i−h_i)_+. Indeed after removing the scalar Smith exponent, the single forbidden entry needs exactly d_i' zero digits. This is precisely the condition of fixing that prefix vertex. Use their common depth c'=min(c,d_1',d_2') in the tripod formula for their stabilizer index J.

For earlier return j, replace L_i by p^(−u_ij)L_i intersect O. If L_i has exponents (a_i,b_i), the replacement has exponents ((a_i−u_ij)_+,(b_i−u_ij)_+) and is on the same tree ray, truncated to the new exponent difference. Intersect the two replacements, compute its exponents (S_j,T_j−S_j) by the tree formula, and let U_j be the corresponding comparison index. Therefore the joint Haar probability is 1/(J product_j U_j). This gives all finite CDF cells of the independent *blocks*: the two tests on a single block need not be independent.

## Determinant fibers of a tripod

Set
```
m = min(c', d_1'−c', d_2'−c').
```
The determinant image of the two-prefix stabilizer is exactly
```
D_m = (Z_p^*)^2 · (1+p^m Z_p)   if m>0,
D_0 = Z_p^*.
```
For a nondegenerate tripod use coordinates based at its branch point, choosing the two longer arms as directions 0 and infinity and the shortest arm as direction 1. Fixing the branch vertex permits a unimodular representative in its local lattice basis. Fixing the first two arms of lengths at least m forces both off-diagonal entries to vanish mod p^m; fixing the third forces equality of the diagonal entries mod p^m. Thus the determinant is a square mod p^m. Conversely, the diagonal return diag(a,a(1+p^m t)) fixes the first two rays outright and fixes the third ray's m-step prefix. Its determinant realizes every unit in D_m. In a degenerate tripod the prescribed vertices lie on a single geodesic, and diagonal returns fixing that geodesic realize arbitrary unit determinants. Determinants do not change with the basis transformation.

For each earlier return j conditional on B_n, the agreement class is a right or left coset of the identity congruence subgroup defined by rows in the intersection lattice. In its Smith frame the determinant image is E_j=1+p^(S_j)Z_p for S_j>0, and all units for S_j=0: expansion of det(I+M) gives necessity and scaling the least restricted column gives sufficiency. Writing delta_j for the prescribed unit determinants, the probability in these determinant fibers is zero unless delta_n lies in D_m and delta_j/delta_n lies in E_j for every j<n. Otherwise it is
```
[Z_p^*:D_m] · product_j [Z_p^*:E_j] / (J product_j U_j).
```
This is Haar disintegration on compact groups: each determinant subgroup has uniform image within the coset, and the comparison indices do not depend on B_n. The formula also holds over a finite ring at precision high enough to contain the indicated constraints.

Example at p=3: the two type-(0,2) lattices sharing one step have three tripod arms of length one. Of the 162 preserving matrices mod 9, all have determinant 1 mod 3. The pair branching at the root has 36 preserving matrices and no such obstruction. Reducing the final budget on either deep arm by permitting one power of 3 changes the corresponding constraint to its one-step ancestor, removes the tripod and removes the determinant obstruction. This concerns linear transport in the lattice model, not a Frobenius lift of the formal source.
