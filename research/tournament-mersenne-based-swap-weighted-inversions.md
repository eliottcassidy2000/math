# Minimum-cost adjacent repairs on a based Mersenne clock

Take the [adjacent rainbow swap law](https://github.com/eliottcassidy2000/math/blob/7bbba9d415ad11af52d10bfa9a0620d60f96d236/research/tournament-mersenne-adjacent-swap-exact-repair-distance.md), where swapping exponents i,j costs w(i,j)=2^d−1 replacements, with d the even one of the two cyclic gaps. Fix the starting vertex of the walk and **do not** allow swaps across its end-to-start seam. Then there is an exact path law for arbitrary two based rainbow orders:

    minimum total replacements along adjacent-swap paths
      = sum of w(i,j) over the pairs whose relative orders differ.

This is a cumulative repair cost, not the final symmetric difference of the two packings. Each adjacent swap reverses one pair, and every differing pair must be reversed at least once. Conversely slide each next desired exponent left to its prescribed position; each slide crosses only a pair out of order relative to the target and reverses it once. The vertex preceding every two-step segment is unchanged by that local swap, as required by the one-swap law.

For reversals the maximum cost is attained (every unordered pair changes order). For odd m there are exactly m unordered pairs for each possible even gap d=2,4,...,m−1: list {i,i+d} around the exponent circle, with no duplication since 2d is not 0 mod m. Thus the exact diameter of the based adjacently operated space is

    m * ((2^(m+1)−4)/3 − (m−1)/2).

In particular it is 90 at five steps (five pairs at cost 3 and five at cost 15).

## What a cheap sequence can and cannot change

Fix a budget cap on the **cost of one move**, not the sum along a path. Put an edge ij in a graph H when its swap cost exceeds this cap. Direct each edge of H by the order of i,j. The connected components of the cheap-swap graph are exactly the acyclic orientations of H. A cheap swap preserves all these orientations. Conversely, two orders inducing the same orientation agree on every expensive pair; the weighted-inversion construction uses only differing pairs, so connects them by cheap swaps. An acyclic orientation has a topological ordering and hence occurs.

For example, at five layers and one-move cap 3, the cheap pairs form a pentagon (exponent gap 2), and the expensive graph is the complementary pentagon (gap 1). Every orientation of a pentagon other than its two cyclic orientations is acyclic. There are exactly 30 cheap components of the 120 based orders. For m odd and m≥5, if all costs through 2^(m−3)−1 are allowed but the top cost is forbidden, H is the usual m-cycle: maximum even gap m−1 means cyclic neighbors. The component count is then 2^m−2. General cap counts can also be read by [Stanley's chromatic-polynomial reciprocity](https://www.sciencedirect.com/science/article/pii/0012365X73901088).

In this model the complete repair cost is determined by pair data, while a restricted move bank retains precisely the ordered edge bits of H. Allowing a swap across the marked seam, rotating the mark, or using arbitrary changes between packings defines a different distance and is not covered here.
