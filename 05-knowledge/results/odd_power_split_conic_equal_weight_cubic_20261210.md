# Equal-weight cubic cancellation on the split conic

2026-12-10. [The rank-three classification](odd_power_cancellation_rank_three_conic_classification_20261210.md) leaves two weighted equality geometries. Euler's dihedral orbit and [Shannon's rotation](https://github.com/eliottcassidy2000/math/commit/73b07bc5b5d68ef209e4c804f96dd0ee3a4264bd) show equal-weight cubic cancellation on the smooth conic. Here is the other geometry, with a tunable exact tetrahedral identity. It is not a coverage theorem.

Let a,r be nonzero rationals with r³≠±1. Put b=r³a and take the four linear forms
\[
 \mathcal P(W)=[rW+raZ,\ -rW+raZ,\ -W-bZ,\ W-bZ].
\]
Their cubic sum is independent of W:
\[
 \sum_{L\in\mathcal P(W)}L^3=2a^3r^3(1-r^6)Z^3.
\]
Indeed the mixed W²Z coefficient is 6(r³a−b)=0; odd powers of W cancel by reflection. Their linear sum is \(2(ra-b)Z\), also independent of W. Their square sum is \(2(r^2+1)W^2+2(r^2a^2+b^2)Z^2\).

Now take the eight forms \(\mathcal P(X)\) and \(-\mathcal P(Y)\) with all coefficients in the cubic sum equal to one. They span rank three, have no proportional pair, and their cubic sum vanishes. The four in each packet lie on one line in projective space; the intersection is \([Z]\) and is not selected. For example a=1,r=2 gives integer forms \([2X+2Z,-2X+2Z,-X-8Z,X-8Z]\) and the negatives of the same four forms in Y. Thus both geometric equality types, smooth and reducible, occur with unweighted rational cubes.

If both packets are shifted by the same H and compared on opposite sides of an identity, their constant, linear and cubic contributions cancel. With \(T(s)=(s^3-s)/6=\binom{s+1}{3}\) one gets
\[
  \sum_{L\in\mathcal P(X)}T(H+L)
       -\sum_{L\in\mathcal P(Y)}T(H+L)
      =H(r^2+1)(X^2-Y^2).
\]
For integer a,r,X,Y,Z one can take H large enough that every tetrahedral index is positive. This is a separable difference-of-squares output on the two branches, unlike the shared smooth conic. It makes no claim that any fixed number of nonnegative tetrahedral numbers represents every integer.

### Exact classification within centrally symmetric four-node packets

For four slopes \(\pm a,\pm b\) with \(ab(a^2-b^2)\ne0\), the requirement that the cubic binary sum be a multiple of \(Z^3\) means its weights annihilate degrees 0,1,2 at those four slopes. That space has dimension one. The weights are antisymmetric on each opposite pair, and the two positive-slope weights satisfy \(a w_a+b w_b=0\). They can all be cubes of nonzero rational coefficients exactly when \(b/a\) is a rational cube. This proves necessity as well as sufficiency for the whole symmetric family, without assuming an isometry of the two lines.
