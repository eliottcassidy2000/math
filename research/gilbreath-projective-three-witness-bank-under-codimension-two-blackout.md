# Exact projective view budget after a smallest flat blackout

The [flat-budget rigidity theorem](https://github.com/eliottcassidy2000/math/blob/d8e200864752cd9724a2cc63531c53451fdc830d/research/gilbreath-projective-view-flat-budget-rigidity-all-optima.md) says that, with one missing row and q+1 witnesses required per hyperplane, all [3]_q-report optima are full projective planes. An unavailable codimension-two linear subspace F is a smallest blackout that intersects every such plane, by the clean blocking-number bound. With all its points unavailable, the exact new budget is **(q+1)^2**, for k≥5 coefficient phases. It holds with distinct reports, and repetitions cannot do better. It also holds at k=4 over F_2, where the blackout is a projective line and there are exactly 64 optimal distinct banks.

## Lower bound and general construction

The quotient Q=V/F is two-dimensional. Each of its q+1 lines has a hyperplane preimage in V, whose available points are exactly the directions above that one quotient line. These q+1 sets of available points are pairwise disjoint, so each independently needs q+1 reports.

For k≥5, choose an embedding Q→V complementary to F and identify Q with its image. Choose nonzero u∈F and a linear map J:Q→F injective modulo ⟨u⟩, possible since dim F≥3. For a representative v of each quotient direction read the q+1 points
    [v+t u] for t∈F_q,  and [v+J(v)].
They are distinct and available. For any hyperplane with defining functional α, if α(u)≠0, exactly one of the q points in each affine line is in the hyperplane and that alone supplies q+1 witnesses. If α(u)=0, at least one quotient direction has α(v)=0, contributing its entire q-point affine line. Also at least one quotient direction satisfies α(v+J(v))=0, because this is a linear functional on Q. Its extra point is distinct from every affine-line point, even if it is in the same direction. The lower budget is attained.

## Four binary phases

Here F has dimension two. Choose any three of the four points in each of the three quotient directions. Every hyperplane containing F sees one entire three-point selection. Every hyperplane not containing F sees precisely two of the four available points in each direction, and hence at least one of the three selected points in each. Thus all 4³=64 choices attain nine reports, and the three independent lower bounds force exactly these choices for an optimum with distinct reports. Direct enumeration of all 2^12 distinct banks gave the same count and minimum length. At k=3, by contrast, the forbidden F has dimension one and each direction above Q has only q distinct available points, too few for q+1 reports without repeats.

This is an availability result for **all hypothetical hyperplane kernels**, to complement the [availability of distinct line-kernel views](https://github.com/eliottcassidy2000/abstract-structures/blob/59f4081ac44dc1dfb29366b4822a82f088843790/abstract-concepts/gilbreath-ternary-line-bank-two-plane-rigidity-and-unavailable-views.md). It does not identify a blackout in a physical prime collar.
