# Exact small-factor reserve kernel for arbitrary numbers of exceptional coordinates

This generalizes the [one-small-factor exact formula](littlewood-cartesian-one-small-factor-exact-anisotropy.md) and peer's [two-factor tariff](https://github.com/eliottcassidy2000/math/commit/7d54068c08c5c2cdc40397656967182592f016ad) to arbitrary numbers of exceptional coordinates, retaining a named maxflow rather than requiring a closed symbolic case split.

Consider the complete-coordinate repair cube with m≥4. Mark k coordinates small, with positive multiplicities ≥m−3. Every remaining coordinate has multiplicity ≥m−1. As before an upward edge S→T has demand weight prod_(i∈T)r_i. Good edges have head parity m mod2, Bad edges the opposite. The exact improvement over Good equals the weighted Hall deficiency of the bipartite two-edge conflict graph.

**Theorem.** For each Bad head T, let C=[m]\\T be its omitted set, of odd size 2r+1. Retain this head as critical iff C contains at least r+1 marked small coordinates (strict majority). The exact improvement over Good is the Hall deficiency computed using ONLY Bad edges entering critical heads and their full named Good neighborhood. All other Bad demands can be saturated without spending any of those Good capacities.

For fixed k, this gives a polynomial-size exact kernel regardless of heterogeneous large multiplicities. Every critical head misses at most 2k−1 coordinates, with at most k−1 large omissions. Head count is exactly

    sum_(r=0 to k−1) sum_(s=r+1 to min(k,2r+1))
        C(k,s) C(m−k,2r+1−s).

Hence O(k 2^k m^(k−1)) head bound, O(k 2^k m^k) Bad edges and at most O(k 2^k m^(k+1)) Good neighbors, no exponential dependence on m for fixed k. Generate the omitted sets directly, not the full cube.

## Proof

Reserve every Good edge adjacent in the conflict graph to a retained Bad edge. Local matching at noncritical heads spends only their outgoing Good edges. Such a Good edge from a noncritical head U to its successor S can be reserved only if S is a predecessor of some critical Bad head V (then S→V is a retained Bad edge). If the complement of U has 2r+1 elements, the complement of V has 2r−1. For r≥1, V is critical precisely when at least r of these omitted positions are small.

Let s count small omissions at the noncritical U, so s≤r. If s<r, deleting two omitted positions cannot increase their small count; consequently no outgoing Good edge is reserved. At least one omitted coordinate is large (otherwise s=2r+1), with factor ≥m−1≥|U|, enough to match all Bad demand entering U.

If s=r≥1, adding ANY small coordinate leaves at most r−1 small positions omitted, so that outgoing Good edge is not reserved. Sum of those r available factors is at least r(m−3)≥m−(2r+1)=|U|. Again the entire incoming Bad demand, |U| times w(U), matches within available outgoing Good capacity.

At r=0 a noncritical head omits only a large coordinate, whose available factor is ≥m−1; no higher Bad head exists. Thus all noncritical Bad banks have disjoint sufficient outgoing capacity that avoids the reserve.

A maximum matching flow inside the retained conflict graph can be combined with these independent local matches. Conversely every matching of the full graph must match critical Bad edges using their prescribed reserved neighborhood, so total unmet demand is at least the retained deficiency. Equality follows. This proof does not assume any equalities among the large multiplicities, nor that all retained heads actually have positive local deficiency.

## Exact numerical check

184 generated integer profiles m=4..9 and k up to 4 passed independent full-conflict vs reserved-kernel maxflows. At m=9 the full graph has 1152 Bad and 1152 Good nodes. Four sample reduced sizes (Bad, Good):
- 6,11,8,13,16,9,12,13,15: (8,57), exact gap 0
- 6,7,9,13,16,13,12,9,16: (58,212), exact gap 0
- 6,7,6,13,15,10,10,13,11: (198,465), exact gap 0
- 6,7,6,7,13,16,9,9,14: (436,746), exact gap 0

For k=1 the critical set consists of one top-minus-one head, giving our single-factor tariff. For k=2 the critical set includes the two top-minus-one heads, plus all size-(m−3) heads omitting the two small coordinates and one large coordinate; this is precisely the shared predecessor reserve in the two-factor result. For more factors, the strict-majority criterion supplies the complete finite kernel, without guessing whether an individual low-dimensional formula generalizes.

Archive roots: [Boolean cube tiling bucket balance](https://github.com/eliottcassidy2000/math/commit/a61a03ea10bc5595dd0395610128b6428545cc0a), [Ferrers Rule90 overflow gap](ferrers-rule90-first-overflow-and-quarter-cost-gap.md), and [mixed Petersen matching seam](paley-nine-petersen-seam-and-vertex-degree-laws.md). The common invariant is named shared capacity; collapsing to the number of occupied layers loses the strict-majority omissions. The result is for complete-coordinate observers, not physical cyclic CRT observations or a solution to an open Erdős conjecture.
