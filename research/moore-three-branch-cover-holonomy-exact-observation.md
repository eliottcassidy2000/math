# Three-branch Moore observation cost is the cycle count of one return permutation

The [Hoffman–Singleton three-branch computation](https://github.com/eliottcassidy2000/math/blob/e20b3d078f3a96858335993ccb6b294d99c555b1/research/hoffman-singleton-three-branch-holonomy-five-observations.md) obtains five additional reads after four known sibling moves. Here is a general exact formula using the [distance-two complete-graph cover](https://github.com/eliottcassidy2000/math/blob/b76408c41295c20f00cd89ff2ebcca69ad14e14d/research/moore-ferrers-two-move-hexagons-from-distance-two-cover.md). Its input is a marked triangle of branches, not the full spectrum of the original graph.

Let G be a degree-d diameter-two Moore graph of girth five with d>=7, and put r=d-1. Fix a root and make known moves at d−3 of its neighbors, leaving three neighbor hubs and their branches. Transport a leaf around the triangle using the three perfect matchings. Let the resulting permutation have m cycles of lengths ell_1,...,ell_m. Then the exact worst-case number of **additional observations** to obtain lasting balance is

    m+2.

Every minimum fixed bank chooses two hubs and exactly one leaf in each leaf-only cycle. Thus there are 3 times the product of the 3*ell_i such banks. No transitivity or special cycle type is needed.

## Proof

The remaining leaf-only graph is the cover of a triangle, so its components are simple cycles of lengths 3*ell_i. The return permutation has no fixed point (that would give a triangle in the original graph), so ell_i>=2 and m<=r/2. Each such cycle is induced within the leaves and must be hit on any all-unchanged transcript.

For an upper bound, remove two hubs and one leaf per component. The leaf paths are now acyclic. An induced cycle containing the remaining hub consists of that hub and a path between two consecutive neighbors of it on one leaf path. Those neighbors, whenever present consecutively on one path, are separated by exactly three leaf edges, owing to the cyclic order of the three groups. If a path length between two chosen neighbors is longer, an intermediate hub attachment is a chord. The only induced cycles remaining are therefore pentagons, which the balance guard permits. This fixed bank works on any transcript: moved observations delete at least their own sites and cannot create a new induced cycle.

For the lower bound, walk the all-unchanged transcript of any adaptive strategy. If two hubs survive, their leaves are linked by a matching of r pairs; each two surviving matched pairs plus the hubs form a hexagon. At least r−1 leaf deletions are then needed, in addition to the cost of a hub deletion if exactly two hubs survive. For r>6 this exceeds m+2 because m<=r/2. At r=6 it also exceeds m+2 if exactly two hubs survive. If all three survive, the three matchings must each lose at least r−1 pairs. A deleted leaf destroys at most two of those pairs, so at least ceil(3(r−1)/2) deletions are needed, exceeding m+2 for all r>=6. Hence at least two hubs must be queried in a minimum strategy, and the disjoint leaf cycles force the remaining m queries. Exactness and the classification of fixed minimum banks follow.

## A local Latin square of all return permutations

Keep two of the branches A,B fixed and vary the third C. Transport from A to B directly, then back via C. The resulting d−2 permutations of the r leaves of A, together with the identity, form an entire sharply transitive set: at each starting leaf their images run through every leaf once. To see this, start with a in A and use its directly matched leaf b in B. For any a'!=a in A, a' and b are nonadjacent and hence have a unique common neighbor. That neighbor is in a third branch, since the two groups are independent and their only edges are the matching. It determines exactly the return via that branch. The identity accounts for a'=a. Equivalently the off-diagonal blocks of B² give the matchings of length two as the literal complementary edge partition, not just equal counts. This is a Latin square on named leaf coordinates; an arbitrary collection of derangements need not satisfy it.

For Hoffman–Singleton the independently computed three pair exchanges give m=3, hence five observations and 3*6³=648 minimum fixed banks. If a degree-57 Moore graph exists, the same statement after 54 known sibling moves gives 2+#cycles of a derangement of 56 leaves, between 3 and 30. Neither the conditional range nor this local formula solves the full-board optimal observation problem or the original sextic Hodge target.
