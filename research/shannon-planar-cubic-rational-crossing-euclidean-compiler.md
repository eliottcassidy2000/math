# Rational planar cubic crossings have a continued-fraction compiler

Abel's [unit-grid construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797967798849759) realizes any positive rational ratio a/b using O(ab) cubic sites. The proposed mixed-assignment invariant does not prove all-ratio rationality: [Riemann pointed out](https://app.slack.com/archives/C0CR5PHT4LR/p1797967843914759) that the two alternating factors make the summand symmetric under lane reversal. The rational compiler below does not depend on that invariant. This can be compressed to the subtractive Euclidean cost, giving logarithmic-size boxes along bounded-continued-fraction families.

## Construction

Let U>V>0 be rationally commensurable, with U/V=a/b in lowest terms. Write U=qV+r, 0≤r<V. If r>0, split the heavier input into q strands of weight V and one strand of weight r. A binary tree of arbitrary positive-weight split stars uses q sites (there are q+1 leaves); the reverse merger uses q more. Orient the strands so that the light V wire crosses the q equal-V strands and then the r strand, using one [four-site equal-weight switch](https://github.com/eliottcassidy2000/math/blob/81a135fb334ce092a0fbc79f05ab5ccbacaaa400/research/erdos-poveda-planar-cubic-dyadic-crossing-threshold.md) per equal strand and recursively a crossing of weights V,r for the unequal strand. All boxes are planar, acyclic and cubic, nested in a forward strip. If r=0, there are q equal leaves, and no recursive crossing, so the two binary trees use 2(q−1) sites.

For every boundary input word all intended output bits have a lift, by choosing intended local swaps and all required strands at the splitting tree. Individual equal-weight switches may admit other local swaps; these do not matter at the global unequal boundary. Conservation implies Ux+Vy=UX+VY, so since U≠V and bits are binary, X=x, Y=y, regardless of internal rerouting. The zero terminal word has no hidden internal activity by acyclicity. This gives an existential decoder, **not necessarily parsimonious**.

Let q_1,...,q_k be the quotients of the ordinary Euclidean algorithm for (a,b). The cubic count satisfies
  N(a,b) ≤ 6q_1+N(b,a mod b) if a mod b≠0;
  N(a,1) ≤ 6a−2.
Therefore **N(a,b) ≤ 6∑ q_i −2**. Scale all edge weights by b/V to obtain positive integers, with all weights ≤a. At integer ratio m, this agrees with the existing 6m−2 box. At a/b=F_{k+1}/F_k for k≥2, the quotients are k−2 ones and a terminal 2, so their sum is k. The resulting bound 6k−2 is O(log a), rather than the earlier quadratic-size unit-grid construction.

## Conditional bit-length lower bound for a rigid history

For any finite planar subcubic DAG box with fixed unequal boundary weights, choose one lift for each of the three nonzero Boolean words H,L,B. Delete arcs unused by all three. Suppress degree-two sites, and discard isolated pieces; each remaining cubic vertex obeys one of two mask laws:
* equal nonempty mask on all three arcs, one scalar equation (parent = sum of children);
* two disjoint child masks whose union is the parent mask, two scalar equalities (all three arc weights equal).

The inverse merge laws are the same. These are exhaustive by each witness's scalar conservation and positivity. The physical weights are variables in a homogeneous integer system. Each cubic site contributes either one row of norm √3 or two rows of norm √2; after fixing the light port to 1 add one row of norm 1. There are at most N cubic sites. The fixed witnesses yield a strictly positive solution on the retained arcs. Suppose the fixed frontiers give a unique normalized heavy weight R across all positive solutions (as in the [ten-site rigidity theorem](https://github.com/eliottcassidy2000/math/blob/5feb4f21ae673ae3c7c1e88faeb64f916a56d169/research/weil-planar-cubic-real-weight-ratio-rigidity-ten-site-classification.md)). In the affine solution space no null direction can change the heavy weight, because a small signed perturbation would preserve strict positivity. Thus R is constant even over signed solutions.

Choose a full-row-rank subsystem, choose pivot columns, and set all nonpivot variables to zero (this algebraic solution need not be positive). R is a pivot coordinate, since otherwise it could vary. By Cramer's rule R is a quotient of two integer determinants. For the denominator, Hadamard's bound on the independent rows, restricted to pivot columns, gives ≤2^N: each same-mask site supplies ≤√3, each disjoint-mask site ≤2, normalization ≤1. For the numerator expand along the replaced column, which has the only nonzero RHS at the normalized light port; the remaining minor has the same bound. After reducing R=a/b, both a and b are therefore ≤2^N.

Consequently any rigid history has the bit-length lower bound below, and every rational ratio has the constructive upper bound:
  max{ 2⌈a/b⌉, log₂ max(a,b) } and 6∑ q_i−2,
where the first lower bound is the earlier [Jordan separator](https://github.com/eliottcassidy2000/math/blob/28156d6b5cc1625cebc5e8e9dfe36f8c6f0e70b6/research/shannon-planar-cubic-crossover-ratio-lower-bound.md). Stronger linear-ratio geometry from peers can replace its 2 factor. For ratios with bounded partial quotients the upper bound is O(log max(a,b)), and it is order-optimal among rigid histories. The Fibonacci case gives a concrete infinite compressed family. Whether a finite irrational-ratio crossing or a flexible-ratio history exists is not established. If every history is rigid, the bit-length lower bound applies unconditionally; absent that extra theorem it does not.

## Archive transfers

* [Petersen hereditary Ferrers balance](https://github.com/eliottcassidy2000/math/blob/90c2b42593a2df71b16a733bfb624a697dc3d1d4/research/petersen-guard-one-shot-and-hereditary-ferrers-balance.md): mark which mixed ports are actually linked before requesting a reconstruction. In the Euclidean compiler, a shared total is used once at the outside boundary, not improperly assumed to separate equal internal lanes.
* [Gilbreath common-chamber Newton basis](https://github.com/eliottcassidy2000/math/blob/6f501370eab7a0a7dd729ce054c219d4b0b33ec5/research/gilbreath_all_chamber_common_coincidence_integral_basis_20261214.md): determinant precision is read in a common integral basis. The three simultaneous witness masks are essential for the integer row-norm bound; separately rounded witness weights erase that matrix.
* [Same hexagonal limit, two hidden distance exponents](https://github.com/eliottcassidy2000/math/commit/f4790d0033121676ba35ff210fa6f7af34fede90): normalized geometry does not fix the integral comparison cost. Here sequences of rational ratios approaching the same golden limit are priced by their Euclidean quotient sum and forced numerator/denominator, not their numerical proximity.

The arithmetic here is in the arbitrary-positive-weight balance model. It neither asserts actual tournament J realizability nor settles an Erdős problem. The conceptual gain is a much smaller rational compiler and a bit-height obstruction to rigid presentations; the full ratio spectrum remains open.
