# The full quartic code has an exact near-arc distance profile

December 12, 2026. The [first three nonzero quartic weights](https://github.com/eliottcassidy2000/math/blob/c0d1d4838c418cee230bf60eacefafa95c30745d/05-knowledge/results/littlewood_tournament_quartic_second_third_cycle_weights_20261212.md) concern unconstrained comparisons. A separate statement fixes the number s of arc changes in a smallest switching-and-reversal representative. For n≥6 and 1≤s≤floor((n−1)/2), the minimum possible number of differing four-cycle signs is
```
s(n−3)(n−s−1).
```
Equality holds for an s-edge star, also for a triangle when s=3, and for no other support shape. In contrast a flipped triangle pays a different price in the [cubic profile](https://github.com/eliottcassidy2000/math/commit/9f47efb415478e03a1714949a67b6d9131bb3c0f).

## Exact subgraph ledger

Choose a support F of changed arcs as an ordinary simple graph, with s edges. Let U be the number of unordered disjoint pairs of its edges, P the number of unoriented simple length-three paths in F (not necessarily induced), and C the number of unoriented simple 4-cycles in F. Then its quartic weight is exactly
```
w₄(F) = s(n−3)(n−s−1) + 2(n−5)U + 4(P−2C).
```
Indeed, expand the indicator of odd overlap between F and each 4-cycle: if j edges of the cycle are changed, its parity integer is j−2 binom(j,2)+4 binom(j,3)−8 binom(j,4). Each changed edge is in (n−2)(n−3) ambient cycles. Each adjacent pair is in n−3 such cycles and each disjoint pair in two. Each changed three-edge subset extends to an ambient 4-cycle precisely when it is a simple path of length three, and then has a unique completion; the four-edge term counts C. Inserting these counts gives the formula.

Every 4-cycle contributes four distinct paths to P and each path has at most one cycle completion, so P≥4C. Both correction terms are nonnegative for n≥6 and equality forces U=0. An edge family with no disjoint pair is a star or a triangle: after choosing adjacent edges uv,uw, the only way an edge can avoid u while touching both is vw, in which case no fourth edge can meet all three. These equality shapes have no length-three path.

Finally every support of size s in the stated range is already minimum in its switching-and-reversal class. A nonempty switch cut has size at least n−1 and a complemented cut has size at least binom(n,2)−floor(n²/4)≥n−1 for n≥5. XOR with such a support cannot reduce s if 2s≤n−1. Therefore the star witnesses attain the profile at the required quotient arc distance, not just at a chosen representation. The identity itself applies at any s, but the range for this sharp quotient-distance assertion is explicit.
