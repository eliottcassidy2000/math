# Unequal matched prism parts: a true four-part arithmetic break

This extends [Gauss's balanced prism completion theorem](https://github.com/eliottcassidy2000/math/blob/f9403276d4791e02a20ad4e7bad32b2b36564019/research/gauss-erdos-generalized-prism-joint-completion.md) in the direction of unequal part sizes. Let r>=4, with paired parts U_i,V_i of the **same** size k_i, but sizes may differ across indices. The two shores have all horizontal edges between distinct indices; the old cross boards are U_i×V_i. Let S=sum k_i. Every original vertex has degree S. We add edges without deleting old edges and require every edge to lie in a triangle. This is one host model for #600/#1033, not an unrestricted result.

**High cap B>=S.** The minimum number of additions is ceil(S/2). This cost and the minimum triangle degree-sum are simultaneously attained. For r>=5 the degree optimum is 3S+3. For r=4 it is 3S+2 exactly when the four part sizes split into two pairs with the same sum, and 3S+3 otherwise. Thus the four-part advantage is not a consequence of the number of color parts alone: it can be lost by a single-unit change in one paired size.

## High-cap proof

The endpoints of added edges must cover every vertical board; otherwise a vertical edge with both endpoints untouched still lies in no triangle. A vertex cover of a complete bipartite board contains all of one side. Select such a whole side on each index. At least S vertices are marked, requiring at least ceil(S/2) additions.

Distribute the indices of odd size between the two shores as evenly as possible, then assign each even index either way. Pair up selected vertices within their own parts, leaving one vertex from each odd part. Pair those across shores, all endpoints of different indices. If one remains, pair it with one fresh unselected vertex on the opposite shore at a different index. Such a different index can be arranged on the excess-selected shore: if there are at least three odd parts that shore already has two, and if there is only one odd part assign at least one even part to its shore. All additions form a matching, with exactly ceil(S/2) edges, and every selected vertex now has a neighbor that completes all its old vertical edges.

New internal edges have S old common neighbors; new off-diagonal cross edges have k_i+k_j<=S old common neighbors. An old horizontal edge has S-k_i-k_j old pages and gains at most two (one per endpoint) under a matching; vertical edges have at most two. No triangle uses two added matching edges. Thus the cap S is valid.

Any new edge forces a triangle with at least two raised degrees. To attain 3S+2, additions must be a matching: a repeated endpoint would have at least two new neighbors, so a triangle on an incident added edge would have raised degree sum at least three. No shore may have three marked parts, because they give an old triangle with all three degrees raised. For r>=5 this is impossible, so 3S+3 is sharp by the high-cap matching.

For r=4, attaining 3S+2 forces exactly two selected parts on each shore, and no marked vertices in other parts. An internal added edge is then impossible: together with any selected vertex of the other marked part on its shore it gives three raised degrees. Thus all marked vertices must be matched across shores, requiring equal total sizes of the two selected pairs. Conversely, if the sums agree, match the selected parts across shores in any bijection. The shores carry disjoint index sets. An added U_i−V_j has old common neighbors only in U_j and V_i, both unmarked; each old horizontal triangle has at most two marked vertices. Thus the degree optimum is attained, with the minimal number S/2 of additions. If the partition does not exist the general high-cap matching attains the next value 3S+3.

## Exact cap needed for the four-part degree advantage

Write H=max_(i!=j)(S-k_i-k_j), the largest old horizontal book. It is the sum of the two largest k_i for r=4, so every new off-diagonal edge has at most H pages. For any balanced pair partition I,J as above, let F be the 2×2 matching transport between their parts; row/column masses are the k_i. If a used pair is i in I, j in J, the old horizontal edges on that pair can gain exactly one page. They cannot gain two, since using a reciprocal direction would require an index selected on both shores.

It follows that the least book cap allowing degree sum 3S+2 is:
- H if some balanced pair partition has a feasible transport avoiding all cross pairs with k_i+k_j=S-H;
- H+1 if a balanced pair partition exists but none has that avoidance;
- impossible if no balanced pair partition exists.

The 2×2 feasibility test is just row and column sums with a forbidden-cell mask. Examples: (1,1,2,2) attains H by matching each size-one part to a size-two part. For (1,2,2,3), the only balanced size split is (1,3)|(2,2); the smallest part has both its cross pairs forbidden at H, so H+1 is forced. For (1,1,1,2), no partition works, so the degree optimum is 3S+3 despite r=4. This is a different obstruction from the [odd-shore phase closure](https://github.com/eliottcassidy2000/math/blob/a7d5f8d709e928285aebe2d0623a4a395fa73356/research/erdos600-1033-odd-shore-two-port-exact-phase-gluing.md): here it comes from whole-board marking followed by the required two-shore balance, not from choosing where a C clock begins.
