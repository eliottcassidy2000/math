# Petersen is the unique rank-four binary exception to quadratic norm selectors

Let S mark any subset of the 15 projective points of V=F₂⁴, and U be its complement. Compare general homogeneous degree-two selectors (nonzero on every mark) with pullbacks of the F₄ norm along linear maps V→F₄. Allow maps of all ranks; rank one just gives a squared linear selector.

**Classification.** If U contains a projective line, a norm selector exists. If U lies in an affine hyperplane missing zero and contains no line, then S contains an entire projective plane and no quadratic selector exists. Otherwise U is exactly a five-point binary circuit, and a quadratic selector exists but no norm selector does. There are exactly 168 marked sets of the latter type, one GL₄(F₂) orbit; each has ten marks and a unique quadratic selector.

## Proof

A surjective linear map to F₄ has two-dimensional kernel, so its norm is a selector precisely when that kernel's three nonzero points are in U. Any lower-rank map with this property also has a kernel containing a two-space. Thus precisely the complements without a line need more analysis.

Assume U has no line. If all its points have value 1 under some nonzero linear functional, that functional's kernel gives a projective plane in S. A homogeneous quadratic on the corresponding three-space has a nonzero zero: its values sum to zero in F₂, since each degree-at-most-two monomial does, and its value at the origin is zero. So it cannot take value 1 at all seven other vectors.

If no functional is 1 on U, then some odd subset of U sums to zero (otherwise assigning 1 to its members defines a linear map on the span). A shortest odd relation is minimally dependent: an even proper subrelation could be deleted and an odd proper one would be shorter. Hence it has at most five points. The line-free assumption and exclusion of zero force exactly five, say c₁,…,c₅. They have one relation, their total sum. Their ten pair sums are distinct, are not any c_i, and exhaust every other nonzero vector. None can belong to U, since it would form a line with its two summands. This proves the dichotomy directly. In finite-geometric terms the circuit is the classical binary elliptic ovoid.

## The selector and its ten-vertex graph

Represent V as the even subsets A of a five-set, by symmetric difference; the c_i correspond to the complements of the five singleton labels. The form Q(A)=|A|/2 mod 2 is homogeneous quadratic, given by sum_(i<j) x_i x_j in incidence coordinates. The unmarked nonzero vectors have weight four and the marks are the ten duads, all of weight two. Its polar form is
```
B(A,D)=Q(A△D)+Q(A)+Q(D)=|A∩D| mod 2.
```
On distinct duads the zero-polar graph is therefore the Petersen graph. Equivalently two marks are adjacent exactly when their line meets U. This recovers the Petersen graph from selector data alone; no orientation, tournament identification, or across-prime descent is asserted. The finite unit-circle archive below already finds Petersen as the distance-two Clebsch layer: the new statement is that this layer is the only pattern where an arbitrary quadratic wins but every quadratic norm pullback loses.

For uniqueness, the difference of two candidate quadratics is supported on U. Its value sum and each first vector moment vanish (every monomial in the pertinent sums has degree at most three in four binary variables). A nonempty support would then be an even zero-sum subset of the circuit, impossible. Hence the quadratics agree as functions; reducing squares to linear monomials is injective on homogeneous quadratics over F₂. The 168 count is 20160/120: ordered bases (the first four circuit points determine the fifth), modulo the 5! orders of the circuit. Exact enumeration of 1024 homogeneous quadratics and 32768 mark sets gives precisely 168 exceptional sets, all at cardinality ten.

For a finite prime bank, this quadratic can be used directly in coefficient CRT: the local norm construction gives a universal degree guarantee, not a necessary shape for the optimal selector on a specified set. For these marks a degree-three norm does exist by the projective repunit bound. The obstruction is therefore a strict quadratic-versus-cubic gap within the norm strategy, not a uniform improvement in the worst-case degree theorem.

## Archive draws

- [Residue pentagon and the Clebsch distance-two layer](https://github.com/eliottcassidy2000/math/commit/b75f4939293794c04521a88a0dd4b620621f034a): provides the old ten-duad carrier against which to recognize the exceptional selector support.
- [Anisotropic determinant gate](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7): suggested distinguishing a genuine quadratic from the stronger condition that anisotropy arises after a rank-two quotient.
- [Square-sum repair duads and tournament seams](https://github.com/eliottcassidy2000/math/commit/f4c9b9084c892565945207ed34a0c07f764a3096): suggested tracking the sum of two marks, rather than just the two individual labels, to reconstruct the graph.
