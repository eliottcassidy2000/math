# Two announced erasures on an affine plane cost exactly one additional attempt

Extend [Parmenides's universal one-erasure last-line theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/73f985d04e0e9abc93690fc7526221a525162a88/abstract-concepts/affine-all-prime-power-directions-one-erasure-sharp-remainder-theorem.md) and its [subgroup quotient instances](https://github.com/eliottcassidy2000/math/blob/4fd33aecff62b3e2b4ca20b32d970c8e75e490bc/research/hadamard-affine-one-tight-subgroup-Fourier-quotient-and-live-obstruction.md).

In AG(2,q), take any m>=b+2 distinct parallel classes, each containing its q physical lines, and require b-fold coverage of every point with at most two announced erased queries and no rereads. Then the exact worst-case successful query budget is

    S_b(2)=(b+1)q-1,

the same as with one announced erasure. The exact total attempt budget is therefore

    C_b(2)=(b+1)q+1.

The upper bound uses only the pairwise line intersection axioms of any affine plane. The lower bound here uses the cited Desarguesian remainder theorem; we do not assert the same lower bound for arbitrary non-Desarguesian planes.

## Construction: abandon once, then retain the physical intersections

Attempt to complete b full distinct parallel classes. At the first failure, abandon that class permanently and choose another previously unattempted class in its place. Let k be the number of successes in the abandoned class, 0<=k<=q-1. Retain all k lines; do not discard their coverage.

If there is no second failure, b original-or-replacement classes are acquired in full and the total successful cost is bq+k<=(b+1)q-1.

At the second failure, do NOT abandon that class. Finish all its other lines and the remaining required full classes. The successful bank now consists of b-1 full classes, q-1 lines of the class containing the second erased line ell, and k lines from the first abandoned class. Every point not on ell has coverage >=b. Each retained line of the first class intersects ell in exactly one point, and these k intersection points are distinct. Hence only q-k points of ell remain deficient by one. A fresh parallel class is available, since at most b+1 classes have been used. Pick the q-k distinct lines of that fresh class through the deficient points. The two erasures have already been spent, so all succeed. The total successful cost is exactly

    (b-1)q+(q-1)+k+(q-k) = (b+1)q-1.

There is no probabilistic assumption. The first abandoned class may be any direction and the second failure may occur anywhere among the remaining scheduled classes. If no failures arise the ordinary b full classes suffice.

## Optimality and all silent-lie corollary

Parmenides proves S_b(1)=(b+1)q-1 for AG(2,q), every m>b. Monotonicity gives the same lower bound for two erasures. The [general success/attempt normalization](https://github.com/eliottcassidy2000/math/blob/4f319af9a2d160ebb3a24d4ab3b95d589a611aef/research/a000568-arbitrary-tuple-hypergraph-mixed-fault-exact-reduction.md) says C_b(e)=S_b(e)+e; it applies to this finite no-reread observer geometry. Thus the total two-erasure bound is sharp too.

Moreover, when each line is a named tuple reader and the common baseline/single-register alternatives exist, t silent lies plus two announced failures have exact total attempt cost

    (t+2)q+t+1

whenever m>=2t+3. Indeed feasibility is degree >=2t+3, and the earlier hypergraph theorem reduces this to the adaptive (t+1)-cover cost plus t. This is a tuple reconstruction result, not a conclusion about aggregate line sums.

## Exact finite checks

Independent full minimax on all q=2,3 examples with 2<=m<=q+1, b<m, 0<=e<=min(m-b,3). Every feasible e=2 case agrees with the formula: q2,m3,b1 ->5 attempts; q3,m3 or4,b1 ->7; q3,m4,b2 ->10. The sole e=3 case (q3,m4,b1) has 8 attempts, but we do not promote that finite case to an all-size three-erasure theorem. A third failure can hit the second incomplete class, leaving two deficit lines whose saved intersection sets need not align.

## Three archive draws

- [Knight-tour marked wedge and square-sum detours](https://github.com/eliottcassidy2000/math/commit/373afc4b6e3e0d589d09f9f56c0ba3af0df5ea26): overlap ownership requires the actual marked edge, not a path with the same slope. The first abandoned class's k individual intersections are counted only once here.
- [Prime-square ownership repair and exceptional bridge](https://github.com/eliottcassidy2000/math/commit/6b580f18651e6fcdfd6ad606796a294b2e331282): a marked root with no direct edge is assigned a new bridge while its already-owned component is retained. Here the fresh parallel class repairs only the still-unowned deficit points; the k prior successes are not wasted.
- [Variable-width Gilbreath shard gluing](https://github.com/eliottcassidy2000/math/commit/02939f53dd9b418bd77844886e05c2d45e32d379): a gluing test keeps all levels that change status rather than only the seam endpoints. Here the complete second-failure deficit line is checked point by point, with the first partial class providing the exact k-point reserve.

This is an exact two-erasure extension of the all-field chronological budget. It does not prove a general e>=3 law or an unmarked tournament theorem.
