# Two additional marked-center shadow cases via common partners

At maximum degree nine and order at least 40, either local hypothesis suffices for a safe ten-set, with no restriction on other touched parents:

1. The center has exactly one free neighbor, and that neighbor is a leaf.
2. The center has exactly two free neighbors, and together they see at most five outside vertices. For order n>=40 the allowance is five plus n-40.

These strengthen the [loss-dependent leaf and shadow bounds](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md) and the [separate touched-parent bounds](https://github.com/eliottcassidy2000/math/commit/ccde41fe7066cd7f817c77110fcfe8f401253be3). They do not claim the next shadow size or the unrestricted case.

## Common partners have to be independent

Keep all isolated link sites and use outsiders avoiding them. Write H for the graph on simple parents whose edges are supports with exactly two contacts. The [order-43 shared-partner swap](https://github.com/eliottcassidy2000/math/commit/33f62ac8f18cb2bac51f69e31c59399a135b3660) still works: for two nonsimple parents x,y, let T_x,T_y be their simple partners on exact-two supports. If the pair xy itself has a representative D, every M_r with r in T_x intersection T_y must meet D by a free edge. Remove x,y,r and insert D,D_xr,D_yr,M_r. Mixed representatives on xr and yr have free contacts at x and y respectively (or replacing r by its mate and the corresponding representative is already safe). Thus D misses both mixed representatives, both miss the mate, and their own edge if present is not free via the common parent r. The only remaining blocker is D--M_r. The entire common-partner set is therefore independent in the free graph of mates, and in H.

## At one free leaf

Take 30 usable outsiders on the eight active link sites. The [repeat-matching ledger](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md) leaves exactly one row: four simple sites supporting a square, four nonsimple sites with all 16 mixed supports, and six exact nonsimple representatives. Any of the latter witnesses a common-partner set containing all four simple sites. They cannot be independent in a square.

## At two free neighbors, shadow at most five

Take 25 usable outsiders and seven active link sites. The same ledger leaves six numerical rows, all with either three or four simple mates and a four-edge link. That link is a three-vertex path and two separate edges. Use the [order-43 joint mate-degree budget](https://github.com/eliottcassidy2000/math/commit/33f62ac8f18cb2bac51f69e31c59399a135b3660): count the ordinary wedge blockers, the mixed wedge blockers, and mate-to-mate slots together, charging also each common neighbor of a nonsimple support and the doubled-support union. All exchanges stay inside the active link and the usable outsider pool, so their proofs still hold.

The finite reduction enumerates all simple masks, nonsimple support multiplicities, and mixed degrees against the individual residual parent caps. With three simple mates the minimum blocker bill is 29, exceeding 24. With four the minimum is 30, so direct capacity alone does not suffice. Every one of its 23 surviving labeled budgets has an occupied nonsimple pair whose endpoints either each have all four simple partners, or have at least seven partners between them with H forced to have four edges. In the former case their whole common set would be independent despite a positive support edge count. In the latter case the common set has at least three sites, but a triangle-free four-edge graph on four sites is a square, with independence number two. The common-partner test clears all 23.

[Pinned integer replay](https://github.com/eliottcassidy2000/math/blob/b5699a56327e5d8e91098ffa6c6cad0f42b05e52/research/hadamard_erdos151_two_isolates_shadow5_one_leaf_20261214.cjs) checks the initial rows and the final labeled reduction. The arithmetic alone is not an appeal to enumeration of unrestricted hosts.
