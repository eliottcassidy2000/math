# Dihedral and generalized quaternion scalar orders: two different hidden digits

The [cyclic Frobenius comparison](https://github.com/eliottcassidy2000/math/blob/ced1bfc130c5fb2f6a698533dc2ca2e7e0406da0/research/scalar-frobenius-saturation-cyclic-frobenius-groups.md) finds saturation for odd dihedral groups. At 2-power order the defect is exact and distinguishes two meanings of “rational character.”

Let h≥2 and take the dihedral and generalized quaternion groups of order 2^(h+1), with rotation x of order 2^h and yxy^−1=x^−1. Set y²=1 or x^(2^(h−1)) respectively. Identify their marks by the h+1 rotation orders and the two parity classes of x^j y. Write A for the maximal integral order compatible with all scalar Frobenius power maps, C for rational-valued virtual complex characters, and R for characters of virtual representations defined over Q.

Both groups give the **same A and the same C** on the marked coordinates, with A/C ≅ Z/2. For the dihedral group R=C. For the generalized quaternion group **A/R ≅ (Z/2)^2**, and the extra factor is not visible in the rational-valued trace table. These are scalar orders, not a projective Lean lift.

## The Frobenius order

The only nontrivial local condition is at 2. The incoming-depth rule gives the rotation edge exponents h,h−1,…,1 from the identity outward. Each of the two other marks is a leaf, of depth zero. In the dihedral group each leaf maps to the identity; in the quaternion group it maps to the order-two rotation. Those rotation values already agree mod 2, so the leaf congruences define the same lattice. Thus the index of A in the ambient Z^(h+3) is 2^(h(h+1)/2+2).

## The rational-valued character table

The four linear characters have x,y values ±1 in both groups. The degree-two irreducibles are indexed by j=1,…,2^(h−1)−1, with rotation trace ζ^(ij)+ζ^(−ij) on x^i and trace zero off rotations, ζ a primitive 2^h-th root. They can be constructed by inducing the corresponding characters of the rotation subgroup, and the degree squares sum to the group order. Group these rows in Galois orbits by d=2^(h−v₂(j)), d=4,8,…,2^h. The rational-valued integral virtual characters are exactly the integer span of the Galois orbit sums. These rows are the same in the two groups.

The squared norm of the orbit-sum row for d=2^a is 2^(a−2), and the four linear norms equal one. A rotation column for order 2^j has weight φ(2^j), and each outside column has weight 2^(h−1). Orthogonality of rows in the weighted inner product gives the square of the table determinant as the product of the row norms times |G|^(h+3) divided by the product of column weights. Its 2-adic valuation is
```
(h+1)(h+3) + (h−1)(h−2)/2 − ((h−1)h/2 + 2(h−1))
= h(h+1)+6.
```
The character ring is contained in the maximal Frobenius order (the usual exterior-power operations on complex representations commute with Galois, and give the Adams Frobenius congruences). Thus the index [A:C] is exactly 2.

## Two independent detectors

Let a,b be the identity and order-two rotation coordinates. The pairing with the trivial character is the average of all values. Its reduction mod Z on A has order two: indeed the function supported at identity with value 2^h is in A and has average 1/2. As [A:C]=2, integrality of this average is the exact test for C.

The multiplicity of the top degree-two Galois orbit (odd j) is exactly (a−b)/2^h, even on A. In fact its orbit sum has values ±2^(h−1) at identity and order-two rotation, and zero elsewhere, and squared norm 2^(h−2). Dividing the weighted inner product by that norm gives the formula. The top multiplicity therefore has a well-defined parity on A.

For the dihedral group, realize every degree-two orbit sum over Q on Q(ζ_d) with x multiplication by ζ_d and y complex conjugation. In the quaternion group the same construction works for d<2^h because x^(2^(h−1)) acts trivially. For d=2^h a real form forces even multiplicity: on the ζ-eigenspace use the antilinear operator y composed with the conjugation of the real form; its square is −I, which forces even dimension by taking determinants. Conversely twice the top orbit sum has a rational model on two copies of Q(ζ_(2^h)), with y(v,w)=(−conj(w),conj(v)). Hence R is cut out by integrality of the average and even top multiplicity. These tests are independent: the identity-supported 2^h function has noninteger average, while the top orbit sum has zero average and odd multiplicity. Their joint map gives A/R ≅ (Z/2)^2.

The elementary order-eight instance has ambient indices 32 for A, 64 for C, and 128 for the rational quaternion representation lattice, versus 64 for the rational dihedral representation lattice. The result pinpoints information a rational-valued scalar comparison cannot certify about the actual chosen integral representation model.
