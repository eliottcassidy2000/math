# The ternary voltage Pfaffian: a Fourier product with unavoidable signs

In the minimum-switch forward-cycle sector, [Heraclitus's star determinant](https://github.com/eliottcassidy2000/math/commit/da7a49847ef8fa794b02e9c118d1fb39cbad7eda) counts spanning line-incidence trees. [Gauss's binary quota theorem](https://github.com/eliottcassidy2000/math/commit/b44cb0bed21ce695e43af6ae7ad931d82776916b) factors the **unsigned** binary count. In ternary voltage geometry the signed polynomial also factors, but a two-dimensional obstruction proves that no assignment of local orientations can turn it into an unsigned product, even for only coordinate directions. This is a minimum-switch lift theorem, not Lovász in general.

## Pfaffian with individual line marks

Let A be any collection of three-point lines on an odd number N of vertices. For the cyclic orientation (a,b,c) on a line L put the alternating form
```
B_L=(e_b−e_a) ∧ (e_c−e_a).
```
Remove one common root coordinate and take Pf(Σ_L x_L B_L). By the [Masbaum–Vaintrob Pfaffian-tree theorem](https://arxiv.org/abs/math/0109104), the coefficients are ±1 for spanning line-incidence trees, zero otherwise. Equivalently, expand the exterior power of the sum; each selected line is a decomposable two-vector, so cannot repeat. For any candidate selection of (N−1)/2 lines, the determinant of the concatenated star incidence columns has absolute value 1 exactly for a spanning tree, and is zero otherwise. This is a direct way to see why arbitrary missing lines keep the same formula.

As a decision procedure, retain independent variables per line. By the [standard randomized hypertree algorithm](https://arxiv.org/abs/0812.3593), evaluating this Pfaffian over an odd finite field of size greater than (N−1)/(2ε) gives false-negative probability at most ε and no false positives. Self-reduction can retrieve a spanning incidence tree by testing line deletions. For weighted exact counting, independent signs η_L give
```
E Pf(Σ η_L √w_L B_L)^2 = Σ_(incidence trees T) ∏_(L∈T) w_L.
```
Orthogonality kills different line sets, even when they have the same direction counts. This is not a claim of a polynomial-time unsigned exact census.

## Closed signed formula on an affine ternary space

On V=F_3^d choose a nonzero generator a for each available direction, take every parallel line, orient it along a, and use a variable w_a shared by that direction. For b∈F_3 write ε(b)=0,+1,−1 for 0,1,2. Put M=(3^d−1)/2. The oriented direction sum is the skew convolution by translation differences. Therefore, up to a single sign determined by root and vertex order,
```
Pf = 3^((M−d)/2) ∏_[χ≠0 mod ±] ( Σ_a ε(χ(a)) w_a ).
```
In fact the additive characters diagonalize the full skew matrix, with eigenvalue i√3 Σ_a ε(χ(a))w_a, and kernel containing the constants. The square of the root-deleted Pfaffian is the determinant cofactor, namely 1/3^d times the product of nontrivial eigenvalues; this follows by adjoining the rank-one orthogonal projection onto constants. Pair χ with −χ and take the polynomial square root. The parity M≡d mod 2 makes the prefactor integral. The identity extends across singular weight specializations by polynomial continuity.

For available directions spanning V, no factor vanishes identically; deterministic powers-of-two weights already give a nonzero evaluation (the largest present power beats the sum of smaller powers). This is a signed analogue of the binary product, not a positive quota certificate.

In the coordinate cube d=3, the signed polynomial has only the permutations of exponents (9,3,1), with coefficients of magnitude 243, and (7,5,1), with coefficients of magnitude 729. The signs alternate under swaps of variables. In general a coordinate swap gives an odd permutation of the points (3^(d−1) swaps), and coordinate reflection also is odd and reverses exactly its direction's line orientations. Hence the signed polynomial is alternating, and odd in each variable. In dimension three this already forces zero on the other four unsigned profiles (3,3,7), (3,4,6), (3,5,5), (4,4,5) from Heraclitus's census. The two surviving magnitudes follow by multiplying the 13 displayed factors. Thus **18,792 of 24,624** coordinate-cube trees fall in profiles that disappear identically under direction-only signed aggregation.

## No local reorientation repairs the sign cancellation

First take F_3² with only two coordinate directions. Its six trees consist of all three rows plus one column, or all three columns plus one row. In each class the default oriented sign is constant: translations are products of 3-cycles, hence even on the augmentation space, and transitively move the selected exceptional line. Interchanging the coordinates is odd, preserves the oriented generators on exchange, and swaps the classes. Therefore their signs are opposite.

To make all six tree signs equal by choosing individual line reversals, the three row signs must be equal (compare trees with all columns and different single rows), and likewise the three column signs must be equal. But the orientation product of a 3+1 tree is then the same in both classes, so the opposite sign cannot be repaired. This coordinate plane is not 3-Pfaffian.

For any higher-dimensional full translation-invariant line family containing a spanning set of directions, choose a basis from those directions, and use a coordinate-plane fiber. Fix basis-direction incidence trees in every other such fiber and fix one lift for every line of a basis-direction tree in the quotient. Any of the six coordinate-plane trees extends to a global tree by this fixed collection. In the star-column determinant, the quotient of the augmentation lattice by the eight within-fiber dimensions sees the same fixed columns for all six choices. Expanding by that splitting factors all six signs into one common factor times the original plane signs (moving whole two-column blocks changes no sign). Thus an orientation coherent on all global trees would restrict to an impossible coherent orientation on the six plane choices. The local sign obstruction survives every higher coordinate dimension, even if extra directions are available.
