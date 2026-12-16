# The marked edge-grid torsion pairing determines a degree-57 completion

The [edge-grid Smith calculation](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore_edge_grid_perfect_codes_and_smith_20261203/README.md) gives the same abstract torsion group for every edge of any degree-57 diameter-two Moore graph. The abstract group does not name the matchings. **Keep its discriminant pairing on marked unit plaquettes, and the entire adjacency is recoverable.** It also gives a local evenness obstruction at prime 2, beyond the Smith list.

Write m=56, X for grid adjacency, M=I+X for the closed-neighborhood matrix, and R,C for the common-row and common-column indicator matrices. Thus X²+X=mI+J−R−C. Write W for integer arrays with zero row and column sums, and V for integer arrays whose row sums and column sums are all one common value c_x. The old Smith group is V/M Z^(m²) ≅ (Z/8)^1508 ⊕ (Z/7)^1299. It has the canonical discriminant pairing of the nonsingular integral form on Z^(m²)/ker(M), with form matrix M on representatives. This quotient lattice is free and its dual is naturally V: an integral functional on the quotient is an integral vector orthogonal to the kernel. Equivalently pair x,y∈V by x·z modulo Z for any rational solution Mz=y.

## An explicit integer link

For y∈V, one has
```
M X y = m y + (m−2)c_y 1.
```
For any single row indicator r, M r=1. Thus the integer vector Xy−(m−2)c_y r maps to my. In particular for all x,y∈V,
```
b([x],[y]) = [x^T X y − (m−2)c_x c_y]/m mod Z.
```
Changing representatives does not change this value, either from the quotient-lattice description or by self-adjointness of M. Each column of M has common row/column sum 1, so each class admits a representative in W after subtracting that column the appropriate number of times. On W the pairing is simply x^T X y/56 mod Z. Its denominator dividing 56 also follows directly from the integer link above.

The numerator of the self-pairing is even since X is loopless and symmetric and m−2 is even. On the binary part, expressed as a length-eight module, this means every diagonal coefficient is even, so the reduction of the unit-scaled pairing mod 2 is alternating. This distinguishes the graph pairing from a diagonal unit pairing on the same abstract group.

## Reconstruction from anchored rectangle signs

Fix one anchor row 0 and one anchor column 0. For i,j nonzero use the named plaquette s_ij=e_(i,j)−e_(i,0)−e_(0,j)+e_(0,0). They form an integral basis of W: the non-anchor entries are arbitrary and the others are determined by the zero margins. For any two such plaquettes, the marked pairing gives the residue mod 56 of the integer s_ij^T X s_kl. This integer has absolute value at most 16, by the sixteen terms in its expansion and Boolean adjacency. Thus the residue determines it with no ambiguity. These recovered bilinear values determine X on W⊗Q. The complementary additive-array space is already fixed: on the constant vector X is 55, and on each centered array depending only on the row or only on the column X is −1. This reconstructs every entry of X. No rational Gram determinant or marking of eigenvectors has to be known in advance.

There is a particularly simple self-read. For any four-corner signed plaquette s, s^T Xs=2 times the number of its two diagonals that are grid edges: the sides lie within forbidden lines and each diagonal joins two coefficients with the same sign. Hence b([s],[s]) is exactly 0, 1/28, or 1/14. The 1/28 case is the witness of a matching cycle of length greater than two: for a row pair i,k and a column a, set b=π_ik(a). The other diagonal is an edge precisely when π_ik(b)=a. Thus the marked pairing reads which matching contacts fail to be mutual involution pairs even before doing the full reconstruction.

This is a conditional exact diagnostic, not an existence contradiction. Neither the unmarked Smith list nor the scalar global spectrum carries the named plaquette pairings. The graph-pairing bridge is analogous to the [nine-clock degree-register metric](https://github.com/eliottcassidy2000/math/blob/9a45236d5367ed118f05176ce8fe2903cb83c819/research/nine-clock-degree-register-critical-pairings-and-rail.md), but the carriers and torsion primes are different. For the status of the existence problem see [Faber and Keegan](https://arxiv.org/abs/2210.09577).
