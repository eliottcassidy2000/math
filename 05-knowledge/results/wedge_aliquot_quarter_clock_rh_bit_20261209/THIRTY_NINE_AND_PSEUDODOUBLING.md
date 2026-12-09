# The 39 channels on the wedge and the square-root-of-two scaling

This separates the [marked prefix flag of weight 39](../fifteen_flag_39_and_joint_marks_20261204/README.md), the [rank-39 line observer](../chess_39_dihedral_knight_integer_20261207/README.md), and the [transpose/Pythagorean triangle](../chess_transpose_39_right_triangle_20261205/README.md).

## The 39 prefix weight belongs to one address axis

A three-bit axis has 8,4,2,1 prefixes of lengths 3,2,1,0. Give a leaf weight 1, an internal prefix weight one plus the number of leaves below it. The total is exactly
\[
 8(1)+4(3)+2(5)+1(9)=15+3\cdot8=39 .
\]
The 15 is the shared prefix tree, and the 24 counts marked ancestor–leaf incidences, one per leaf on each internal layer. This puts the old weighting *on the axis* of the 8×8 address board. It is neither the number of addresses nor an orbit count on the 1/8 wedge.

## An exact new 9-versus-4 restriction of the old rank-39 line observer

On an even d=2m square, d≥4, take the usual row, column, both diagonal directions. The [four-line ghost factor](https://pub.math.leidenuniv.nl/~tijdemanr/DiscTom.pdf) on a board polynomial P is
\[
 P=DQ,\qquad D=(x-1)(y-1)(x-y)(xy-1),\qquad
 \deg_x Q,\deg_y Q\le d-4 .
\]
Indeed each substitution encoding a line family vanishes iff its factor divides P; the distinct factors are relatively prime and the bidegree bounds follow. The unrestricted observer has rank 6d−9, or 39 at d=8.

Now restrict to **square-symmetric boards before scanning**. These have exactly binom(m+1,2) free wedge coordinates. Transposing x,y negates D; reversing x or y with the degree-three reversal also negates D. In characteristic not 2, for DQ to be square-symmetric its Q must therefore be antisymmetric under each coordinate reflection and transpose. Coordinate reflection on the odd (d−3)-square of Q leaves m−2 positive-side coefficients per axis, with the center zero in the antisymmetric sector. Transpose imposes skew symmetry on the remaining (m−2)-square. This is a ghost space of dimension binom(m−2,2), so the wedge restriction has rank **3m−3**. At d=8 the wedge has one exact invisible direction, given by
\[
 D\big((1-x^4)(y-y^3)-(x-x^3)(1-y^4)\big).
\]

In characteristic two those signs all become plus. Now Q itself is a square-symmetric board of side d−3, with m−1 folded indices on each side. Its ghost space has dimension binom(m,2), so the restricted rank is **m**. At 8×8 this gives **rank 9 for ordinary characteristic-zero sums but rank 4 for parity sums**, on the same ten wedge coordinates. This does not assert that the invariant space of the line-data *quotient* in characteristic two is the same as the image of invariant input boards. It is an exact restriction theorem and a clear example of why \(9/4\) as a rank ratio does not by itself identify an RH or multiplication bound.

## The square-root-of-two step is a marked operator

On the integer plane use G(x,y)=(x−y,x+y), multiplication by 1+i. Then
\[
 G^TG=2I,\qquad G^2=2R_{90^\circ},\qquad G^4=-4I.
\]
One step multiplies lengths by sqrt(2) and maps to the checkerboard parity lattice (index two); two steps multiply lengths by two, rotate by a right angle, and scale areas by four. On the square wedge this rotation disappears. Four marked steps are the signed radix-four operator −4I, not a positive dilation before forgetting the sign. The operation descends to unmarked D4 orbits because it commutes with rotations and moves a reflection only by a quarter rotation.

The old transpose fraction 1/d is a separate exact angle parameter. The complement angle parameter is (d−1)/(d+1), and Gaussian squaring (d+i)^2 gives the triangles (3,4,5), (15,8,17), (63,16,65) for d=2,4,8. This explains the half, quarter and eighth **fixed-cell fractions** without equating them to the D4 orbit sizes or to the 39 readout rank. What transfers to the timed bit is the marked change of observer: the fold can discard a sign or orientation that another timed reading must restore.
