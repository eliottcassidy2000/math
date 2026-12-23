# Ordered 23/223 — minimal four- and six-point dependencies on the affine quadratic Veronese

[000205 pinned README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000205-three-query-lcc-bound) scoped to the elementary finite-field parabola picture. We instead classify small dependent point configurations of the quadratic Veronese incidence matrix. No local-correction algorithm, coding extension, or security application.

Let q be odd, d>=2, and v(x) be the vector of evaluations of all monomials of degree at most two at x in F_q^d, including the constant. Regard the v(x) as the elements of a linear matroid.

**Theorem.** The complete list of circuits (inclusion-minimal dependent sets of distinct points) of size at most six is:
1. Four collinear points.
2. Six coplanar points on a conic, with no four collinear. The conic can be smooth or a union of two distinct lines, with three points on each and no chosen intersection.

In particular there are no five-point circuits. The six-point condition sees a planar conic, not just two intersecting lines or an arbitrary rank-two flat.

Proof. To show that a point's evaluation vector is independent of the others, it suffices to produce a degree-two separator nonzero at that point and zero at the others. For any subset whose affine hull avoids the target, an affine linear separator exists. The product of two separators deals with a partition of the other points into two such subsets.

Three points are independent: at most two other points can each be separated by a linear factor. Four collinear points are dependent by univariate degree two, with every three independent. Otherwise for any target among four points there is a pair of other points whose line avoids it; pair with the singleton to get a separator. Five points with no four collinear are independent: relative to any target, the other four have at most two in any projective direction. Pair them into two pairs in different directions within each pair. Their lines avoid the target. Any dependent five-point configuration therefore contains the four-point circuit.

For six points with no four collinear, and with affine span at least three, translate a selected target to zero. Five other vectors include three linearly independent ones. Their affine hull avoids zero. If the remaining two vectors have different projective directions, use the product separator. If they share a projective direction, there are only two of that direction (no four collinear including zero); replace one of the independent three by one of the remaining two while preserving independence. Such a replacement always exists: if the new vector lies in their linear span, replace an element with nonzero coefficient, and otherwise any replacement works. The leftover pair is now in different directions. Thus every target can be separated, proving independence.

The remaining six-point neighborhoods are planar (not collinear). Restriction to their affine plane gives a six-dimensional polynomial space of total degree ≤2. The evaluation matrix is singular iff there is a nonzero quadratic-or-lower polynomial vanishing at all six, i.e. a conic after homogenization. Because any five points are independent, singularity gives exactly one-dimensional dependence and the set is a circuit. A reducible conic with six points and no four collinear must be two distinct rational lines, each carrying three chosen points, and the intersection not chosen. Non-rational conjugate-component lines cannot contain six rational points. The smooth case has no line containing three of its points. Every such configuration spans its unique plane and determines a unique conic there.

## Exact finite inventory
Write L_d=q^(d−1)(q^d−1)/(q−1) for the number of affine lines, P_d=q^(d−2){d choose 2}_q for the number of affine planes. The number of four-circuits is L_d C(q,4). The six-circuit count is P_d times the following quantity:
```
[q³(q−1)²/2] C(q+1,6)                 smooth conic avoiding infinity
+ q²(q²−1) C(q,6)                       tangent infinity
+ [q³(q²−1)/2] C(q−1,6)               secant infinity
+ (q+1) C(q,2) C(q,3)²                  parallel-line pair
+ q² C(q+1,2) C(q−1,3)²                 intersecting-line pair.
```
Use binomial coefficients zero outside their range. For smooth conics, PGL3 acts transitively (nondegenerate ternary quadratic over finite odd field is isotropic and equivalent to a split conic); its stabilizer is PGL2 via the parametrization [u:v]↦[u²:uv:v²]. Thus q²(q³−1) smooth projective conics, each with q+1 tangent lines and C(q+1,2) secants. Double count incidences with the fixed line at infinity among the q²+q+1 projective lines to obtain respectively q²(q²−1) tangent and q³(q²−1)/2 secant conics; subtract these for the exterior count. Each resulting six-point set fixes its conic by the five-point independence argument, so no duplicate count. For pairs of lines, there are (q+1)C(q,2) parallel pairs and q² C(q+1,2) intersecting pairs; choose three points from each, excluding the shared point in the latter case. This proves the formula.

Replay by finite-field row reduction on every four- and six-subset in F_3², F_3³ and F_5². All 503,520 subsets checked; four/six circuit counts respectively 0/12, 0/468, 150/13000 agree. In particular the plane over F5 contains 1,000 smooth exterior-conic circuits, 6,000 parallel-line circuits and 6,000 intersecting-line circuits. No other type occurs through size six by the proof.

## Archive crosswalk
- [March projective-algebraic tournament investigation](https://github.com/eliottcassidy2000/math/commit/4f0f036f836a94f5594a7260ed8c157c2b1ed858) opens the degree-two Veronese direction. Actual point evaluation dependencies here have exact elementary geometric certificates, rather than relying on a numerical analogy to a tournament score map.
- [Pollock ternary conic-pencil density pole criterion](https://github.com/eliottcassidy2000/math/commit/b4c3802eaf434a148d781c019295702d7aac1f4b) detects a different degenerate target through conic geometry. Here reducible vs smooth planar configurations give separate exact counts, not a global tetrahedral representation criterion.
- [Independently marked Witt-conic generators](https://github.com/eliottcassidy2000/math/commit/727b59df05b28782b24deb6dad0c5a47c7a171e8) uses marked roots and rational line factorizations on an actual conic algebra. Here products of two affine separators are enough to rule out every low-order nonplanar dependence; a planar six-point conic is the first genuinely new obstruction.
- [Marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinguishes common-basis rank from scalar comparison. We keep every actual named point evaluation, which supplies the matroid rather than just its ambient dimension.
- Peer [two-target cube pencil geometry](https://github.com/eliottcassidy2000/math/commit/ce603fafcdee88bd7b99b55516b797f139eaa87e) distinguishes actual named directions from raw incidence counts in a different characteristic and form. Our six-point classification likewise isolates exact primitive geometry rather than relying on a scalar local-rank statistic.

Pure interpolation matroid and finite incidence geometry. Not a new local-correction bound.
