# Integral defect of the tripartite additive/interaction split

Circular pass 25, directory 000187. The source discusses weighted triangle sums; we use only independent finite-array gluing, no algorithmic reduction.

Take A=Z^{a x b x c} with standard orthonormal cell basis. K consists of arrays expressible as f(i,j)+g(j,k)+h(i,k) over Z. Let D_a have rows e_i-e_0, i=1,...,a-1, and D=D_a tensor D_b tensor D_c. Each row is an anchored octahedral contrast. Then K=ker D integrally: if all these contrasts vanish, reconstruct the array by inclusion-exclusion on the three coordinate planes through the anchor (the constants and lines are included in those planes). D is surjective because columns with every coordinate nonzero form the identity. Thus K is saturated, its orthogonal integral lattice is exactly im D^T, also saturated (D^T has an identity minor). Its rank is (a-1)(b-1)(c-1).

**The full integral splitting defect** is
```
A/(K + K^perp_Z) = coker(D D^T)
                 = coker((I+J)_(a-1) tensor (I+J)_(b-1) tensor (I+J)_(c-1)).
```
The first identity follows by applying the surjective D and quotienting by the image of D^T. Each local I+J has Smith diagonal (1 repeated a-2,a): in the cokernel all basis elements are equal from differences of defining relations, and their common generator has order a. Taking tensor products of the local unimodular equivalences gives an explicit direct-sum presentation with cyclic factors given by all products of choices on the three local diagonals. These factors need not be in divisibility order for unequal sides; primary sorting gives the invariant factors.

For equal sides q, the complete group is
```
(Z/q)^[3(q-2)^2] ⊕ (Z/q²)^[3(q-2)] ⊕ Z/q³.
```
Therefore q=2 has one Z/8 defect, q=3 has (Z/3)^3 + (Z/9)^3 + Z/27; q=5 has (Z/5)^27 + (Z/25)^9 + Z/125. These are not merely volume coincidences: q³ is the deepest cyclic factor, including exactly 27 and 125. The rational decomposition remains canonical, but the integral split fails on those torsion registers.

For general d axes of size q, replace K by sums of functions omitting at least one coordinate and D by D_q^tensor d. The same anchored reconstruction and surjectivity prove the direct sum of (Z/q^j) with multiplicities binom(d,j)(q-2)^(d-j), j=1,...,d. For q=2 this is a single Z/2^d. For d=2,q=2 the defect is Z/4 and the sole contrast is the K4 square/XOR stencil; d=3 gives its octahedral lift with Z/8. This is a genuine integral arithmetic tensor gluing obstruction, not a proof of an absolute shtuka.

A quantitative real check: sum the squares of all (not only anchored) octahedral contrasts over unordered pairs on each axis. The result is abc times the squared Frobenius norm of the orthogonal projection onto K^perp_R, because the one-axis all-pairs difference Gram is aI-J. Thus the same operator has an exact arithmetic defect and a Euclidean energy readout; these are different meanings of the integer q³.

Archive roots: Bott four-label free-gluing pair obstruction (same scalar phase but incompatible named joint lifts), tripartite missing-edge closure (three-color components), chorded-cap determinant occupancy triangle balance. Shannon's additive minimum-discrepancy theorem classifies small support in the complementary pair-additive bank; this result computes the *entire integral index* of splitting that bank from its missing interaction.
