# Even dicyclic parameters: one scalar bit plus one Schur bit per odd divisor

Let Dic_m have x of order 2m, yxy⁻¹=x⁻¹, y²=x^m. Write 2m=2^h u, u odd, h≥2. Let A be the maximal scalar Frobenius order, C the rational-valued virtual complex character lattice, and R the lattice of virtual representations over Q. Then
```
A/C ≅ Z/2,        A/R ≅ (Z/2)^(1+τ(u)).
```
For the dihedral group on the same rotation group, A and C are the same marked lattices, and R=C. This unifies the [pure 2-power comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ae7c6a317d7721a43dca2b731dc36d42351f0ca7/notes/scalar-dihedral-quaternion-frobenius-character-two-digits.md) and the [odd-parameter calculation](https://github.com/eliottcassidy2000/math/blob/eb17f986d5cc276cc2f44ff3601b917cd6ba327b/research/scalar-dicyclic-odd-rotation-many-schur-digits.md), with the latter having no scalar bit because its two outside marks merge.

## Marked leaf condition and one scalar bit

The rotation subgroup K has a rational mark per divisor of 2m. The two outside classes, indexed by parity of the exponent in x^j y, are separately rational: inversion preserves parity because m is even. In the dicyclic case each is a 2-power leaf pointing to x^m; in the dihedral case each points to identity. The cyclic 2-power grid already has an incoming chain of length h−1 at the involution mark, so adjoining those leaves does not increase its edge weight. All odd prime maps fix each outside mark and cannot alter the incoming depths on the rotation grid. Thus in both groups A restricts on K to the full cyclic order, with independent outside values L₀,L₁ both congruent modulo two to the identity value. This uses the [incoming-depth rule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md).

Write a_d for the unique primitive-conductor coefficients of the rotation restriction in the [cyclic basis](https://github.com/eliottcassidy2000/math/blob/bda504950750908b3808611af129b157c5d1b05a/research/scalar-cyclic-character-order-saturates-frobenius-depth.md). The identity value has parity a₁+a₂, since φ(d) is even for d>2. For d>2, a single Galois orbit of degree-two irreducibles gives the primitive-conductor row on the rotations and zero on both leaves. The four linear characters have x,y independently ±1 for both groups. For each x sign, their sum of coefficients is a₁ or a₂ and their difference of coefficients is an integer D₁ or D₂ with that same parity. They give L₀=D₁+D₂ and L₁=D₁−D₂. Consequently C is precisely the extra test
```
(L₀+L₁)/2 ≡ a₁ (mod 2).
```
The other difference congruence follows from the known common parity of both leaves. Varying the first leaf by two violates this test while staying in A. In particular the test is independent of every coefficient on K of conductor >2.

## Schur bits

For each d>2 dividing 2m, the degree-two orbit lifts rationally by conjugation on Q(ζ_d) unless v₂(d)=h. In the exceptional case x^m acts as −1. The eigenspace antilinear determinant argument forces its multiplicity even, and y(v,w)=(−conj(w),conj(v)) on two copies is an actual rational double. The same construction and separation of distinct eigen-conductors are detailed in the linked odd-parameter proof. In the dihedral group y²=1 and plain conjugation works in all conductors.

Hence in Dic_m the additional tests are exactly a_d≡0 mod 2 for d=2^h e, e|u. They are independent already on A: its cyclic restriction is surjective, and the scalar test can be corrected independently with a two-unit change in one leaf. All detectors are binary homomorphisms on A, ruling out a cyclic fourfold loss. For example m=6 has u=3 and three independent lost digits: one leaf congruence and the two Schur parities of conductors 4 and 12. No projective arithmetic lift is claimed.
