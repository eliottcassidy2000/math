# Erasing an entire affine flat gives a binomial Smith loss

Let the parity-cut bank initially contain every nonzero address on d free signs. If the erased addresses form one r-dimensional affine flat not containing zero, the exact removed Smith factors are

    2^(d−1−j) with multiplicity binom(r,j), for j=0,…,r.

Trivial factors of order 1 are understood to remove one rank slot rather than change the cokernel. This extends the [four-address affine-plane loss](https://github.com/eliottcassidy2000/math/blob/3e68fbddb844c2cd8a267f4b321448f91d4864be/research/hardy-parity-cut-four-address-erasure-smith-affine-plane.md) and explains why the answer depends on the affine geometry, not which coordinate supports happen to be sparse.

## The integral affine move

In the full-bank cokernel, use the complement-indexed coordinates from the four-address result: coordinate A⊂[d] has order 2^(d−1−|A|) and the relation for erased address T is evaluation of the Boolean monomials x_A at x=1+T. The A=[d] coordinate can be treated as a zero group. The collection of all these evaluation vectors, allowing even the abstract one corresponding to T=0, admits an action of every affine invertible Boolean substitution.

To verify this integrally, replace each variable by an arbitrary affine binary form, expressed as a multilinear integer polynomial on the cube. An individual parity form has in degree j≥1 coefficients divisible by 2^(j−1); its constant is integral. A product of |A| such forms has coefficient in degree |B| divisible by 2^max(0,|B|−|A|). This follows by expanding products and reducing x_i²=x_i, since the sum of factor degrees is at least the final support size. This is exactly the divisibility needed for the coefficient to define a map from a coordinate of order 2^(d−1−|B|) to one of order 2^(d−1−|A|); any coefficient coming from the formal zero coordinate A=[d] is also harmless in this rule when it occurs as an input coordinate. Applying the same argument to the inverse affine map and composing the integral multilinear substitutions proves that the induced map is an automorphism. It transports one evaluation vector to the evaluation vector at the affine image of its point.

Send the missing affine flat (in these complemented coordinates) to the first r-coordinate cube, with other coordinates zero. Its evaluation vectors vanish outside monomials supported on the first r positions. Inside they form the Boolean zeta matrix including the constant: a unimodular square matrix with rows the 2^r cube points. The added relations therefore remove exactly those coordinates, one factor for each subset of the first r positions. No other factors change.

For six free signs, erase eight addresses forming an affine three-flat: the removed factors are 32 once, 16 three times, 8 three times and 4 once. The same affine-flat count does not say that a comparable distribution of eight unrelated addresses has this signature. This result concerns exact address losses in the signed integral model, not erased report values, quotient geometry on unmarked charts, or positivity.
