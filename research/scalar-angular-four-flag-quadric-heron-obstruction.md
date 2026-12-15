# Four tangent flags: the obstruction after triangle holonomy

The [conic flag test](https://github.com/eliottcassidy2000/math/blob/7b1c1efd9e6a6ae065c6e59dafc5e2ce3ab7764b/research/scalar-angular-tangent-conic-cycle-holonomy.md) uses triangle holonomy to glue prescribed transverse flags in a projective plane. In a projective three-space the same triangle test makes the candidate *symmetric* but does not make it smooth. The second obstruction is exactly Heron's polynomial on three complementary-pair products, the same polynomial as in the archive's [three-exit variance deficit](https://github.com/eliottcassidy2000/math/blob/028c7767c79ef213d2483cfdbf076c2c4109b686/research/hardy_gilbreath_brownian_exit_heron_defect_and_fourth_cumulant_20261214.md). That is an algebraic identity, not an identification of the two models.

## Reconstruct the form, then test rank

Given transverse flags (P_i,ℓ_i) on spanning points in any dimension over a field of odd characteristic, triangle holonomy one gives relative covector scales c_i, unique up to a common multiplier. Define the form S by S P_i=c_iℓ_i on a chosen basis. Pair consistency makes S symmetric, and pairings with that basis show that every remaining flag is respected. A nonsingular quadric exists exactly when S is nonsingular. Equivalently the supplied tangent covectors span the dual: their span is the image of S. In projective dimension two this last test is automatic because a 3×3 hollow symmetric matrix with nonzero off-diagonals has determinant twice their product.

More generally allow zero cross-pairings. Firstly neither direction of an edge can vanish alone. On the remaining undirected graph, every cycle product of the nonzero ratios must be one; a spanning forest with fundamental cycles suffices. The same basis proof then works, with one independent multiplier per connected component. The rank test is independent of those multipliers since column scales on the basis are units. Triangles cannot replace arbitrary cycles on a sparse comparison graph: use a hollow matrix on the coordinate basis supported on a chordless cycle, with one directed edge weight changed from 1 to a different unit. All triangle tests are vacuous but that cycle does not glue.

## Exact four-flag obstruction

Take four independent point representatives in P³. Once the scales are fixed, write s_ij for the six nonzero entries of the symmetric form in this basis, and put
```
X=s_12 s_34,  Y=s_13 s_24,  Z=s_14 s_23.
det S = X²+Y²+Z²−2XY−2XZ−2YZ.
```
The expansion pairs the three products from disjoint transpositions with the six four-cycles. The result is also minus the Heron area polynomial in the squared sides X,Y,Z. Everything is invariant under rescaling the original point representatives: each of X,Y,Z picks up the same nonzero product.

For example s_12=s_34=2 and all other s_ij=1 give (X,Y,Z)=(4,1,1), and S has kernel (1,1,−1,−1). Every triple extends to a smooth quadric in P³: the restriction to its three coordinate directions is already nonsingular, and with that triple fixed the fourth diagonal entry is free and can avoid the unique singular value. All four together force that fourth diagonal to be zero, leaving the uniquely prescribed singular quadric. The example works over every odd prime, since 2 and every triple determinant are nonzero.

## How often does the rank obstruction occur?

Over F_p, let U=Y/X and V=Z/X and look at D=det(S)/X²=(V−1−U)²−4U. Among the (p−1)² nonzero pairs (U,V), the counts are:
```
zero          p−2
nonzero square (p−2)(p−3)/2
nonsquare      p(p−1)/2.
```
D vanishes iff U=t², V=(1+t)² for t≠0,−1, and this parametrization is injective: U fixes t up to sign and the two resulting V differ by 4t. For the other counts, for each U≠0 the quadratic-character sum over all V is −1, since w²=z²−4U has p−1 solutions by factoring (z−w)(z+w)=4U. Deleting V=0 subtracts 1 except at U=1, giving total square-minus-nonsquare count 3−2p. Every ratio pair has the same number of symmetric marked Gram representatives, so these also give the proportions on six independent nonzero entries after holonomy. For p=3 one quarter of them are singular, and every invertible one has nonsquare determinant.

This is a marked finite flag comparison and a direct extension of the triangle-ratio test. It does not construct a Lean lift or an absolute shtuka.
