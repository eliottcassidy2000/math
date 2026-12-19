# A unitriangular shear realizes every extra matrix digit

In the [additive shear-grade theorem](https://github.com/eliottcassidy2000/math/blob/92593e90d6c5ae453472cf9c5d07a3810067301d/research/automorphism-loop-upper-center-additive-shear-grades.md), the exact matrix-grade bound can be attained even when the ordinary complement-layer read is identically zero. Let A=UT_n(F_p), the group of unipotent upper triangular matrices, with H=F_p^n its natural column module and T=H⋊A. Then for 1≤j≤n,
```
C_j = 1 + span{ E_ab : b−a≥n+1−j },
dim(C_j/C_(j−1)) = j−1 .
```
For j≤n−1 the projection of this layer to Z_j(A)/Z_(j−1)(A) is zero, while the matrix read is **onto** E_j/E_(j−1). At j=n the ordinary read is still zero if the ordinary upper series is continued constantly after its class. The shear itself contributes one generator to each Z_j(T)/Z_(j−1)(T), so those successive layers have dimension j.

**Calculation.** The augmentation ring image I is the strictly upper triangular matrices. The lower flag I^rH spans e_1 through e_(n−r), and its upper annihilator flag H_s spans e_1 through e_s, with the usual saturation conventions. For a matrix unit E_ab from the image of I, the test X(I^r H)⊆H_(j−1−r) is strongest at r=n−b if that falls in the tested range; if it falls past the range then testing at r=j−1 already forbids the unit. The result in either case is exactly b−a≥n+1−j. These are independent entrywise restrictions, so E_j is exactly the indicated span.

The ordinary upper center Z_j(A) consists of units whose off-diagonal entries have distance at least n−j whenever j<n. This follows by commuting an entry with the elementary step matrices, or from the standard upper central series of a unitriangular group. For a direct check that avoids invoking this formula, every strip of distance at least n−j is inside Z_j(A) by induction: commutators add at least one to the superdiagonal distance. Thus E_j already lies one step deeper than required for Z_j(A), and C_j=1+E_j. Moreover 1+E_j is contained in Z_(j−1)(A) by the same inclusion. The new allowed superdiagonal has j−1 entries; their additive digits are independent and realized by units 1+X. The split layer then adds one H digit. Equivalently, T identifies by block matrices with UT_(n+1)(F_p), which supplies a separate check of the dimensions.

For j=2 this is the first nontrivial extra complement digit, the corner E_(1,n); for j=n it records the full first superdiagonal of A. Thus the ordinary central layer can see none of the complement contribution, even when that contribution grows linearly with the step. This is a semidirect-product testbed, not a claim that such a natural module comes from a finite automorphism loop.
