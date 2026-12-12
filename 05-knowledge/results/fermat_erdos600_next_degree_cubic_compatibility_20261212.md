# The degree-five equations do not prune the cubic leading candidates

**Exact negative test with a rank census, in the restricted ternary voltage model for Erdős #600.** In the translation-free branch one cannot finish just by pairing the highest second-moment layer with the next layer. Every one of the leading cubic candidates from [Cauchy’s degree-six census](https://github.com/eliottcassidy2000/math/commit/c22ec5819a48f46a4352a0a0b9263abd2c125a56) admits quadratic terms satisfying the degree-five equations. This is not a count of full nonlinear solutions.

Use the familiar gauge quotient with degree pieces (2,14,28,23) in degrees zero to three. The [flat-voltage chart](https://github.com/eliottcassidy2000/abstract-structures/blob/acb4184b366e1e76c51994f0cb881caeda8a3b97/experiments/euclid_erdos600_quartic_macaulay_replay.js) is reused. For each nonsingular displacement (choosing an orientation), square the six route voltages and add. This is a reduced polynomial in four ternary start coordinates. To read its actual degree-j coefficients, use tensor product interpolation on the three points of a coordinate line, rather than lifting naively to a polynomial without x³=x.

The degree-six equations depend only on the 23 cubic coordinates. They span 20 quadratics with a six-dimensional common radical under polarization. Choose an echelon complement of dimension 17. Identify a nonzero vector and its negative by setting the first nonzero coordinate to 1. Exact enumeration of its 64,570,081 nonzero signed pairs yields 1,120 feasible signed pairs, agreeing with Cauchy's 2,241 quotient candidates including zero. All 729 radical shifts are invisible in this layer.

For the degree-five test distinguish the chosen quotient cubic vector y, the six radical coordinates r, and the 28 quadratic coordinates v. The highest coefficient that can contain v there is the cross-product of cubic and quadratic pieces; lower pieces cannot enter. A direct interpolation of the coefficient tensors shows both r·v and r² terms vanish in degree five (the full polarized coefficient rows of those types are zero). Thus at fixed y the next layer is linear in (v,r), with a constant term quadratic in y. The remaining coefficient rows have rank 52 before a choice of y.

For each of the 1,120 feasible signed y, compute the rank of the degree-five system, and separately the rank of its columns belonging to v. Both ranks agree in *every* case:
* 40 signed y: rank 10, so every radical choice admits 18 free quadratic coordinates after solving the degree-five equations.
* 1,080 signed y: rank 14, so every radical choice admits 14 free quadratic coordinates.
* y=0: no degree-five equations in this slice.

Equality of the two ranks and augmented consistency say more than merely some lift: each of the 729 shifts of every cubic quotient candidate admits quadratic coordinates. Degree four is the first lower layer that can prune these candidates. For the nonzero cases its inputs may be narrowed to affine charts with 24 or 20 coordinates (radical + quadratic), before adding the remaining 16 coordinates of degrees one and zero.

[Exact runnable replay](https://github.com/eliottcassidy2000/math/blob/4a4aebc923c55506d04f4b6e05ed839345302673/05-knowledge/results/replays/fermat_erdos600_cubic_next_degree_test.js). The 40 low-rank signed candidates are not the points of a linear projective 3-space in this chart (their span has dimension 14); identifying their invariant geometry may simplify the degree-four test. No conclusion about the unrestricted Erdős problem follows.
