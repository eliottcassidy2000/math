# Duplicated one-page rails: two spokes per tip, and a bulk repair

Start with the [private-tip prism repair](https://github.com/eliottcassidy2000/each-problem/commit/3aa65f029711bcd1b279aacd72df2d0b020ddb1a) and the [atlas's prism conflict control](https://github.com/eliottcassidy2000/abstract-structures/blob/8f67dd8bece7f002e9d069509260218f5bb05a0e/abstract-concepts/book-graft-matching-prism-and-two-page-increment.md). The bare duplicated carrier below need not contain a 2-factor in its base. All statements are same-order repairs in this named host.

Let H be any graph with exactly one triangle on each edge. Make two induced copies a_v,b_v of its vertices, keep a rung a_v b_v for each v, and give that rung its unique triangle via a separate tip t_v. There are no other edges. This is a one-page host.

## One spoke per rail at every nonisolated tip

Orient each base triangle cyclically, which is consistent since the triangles do not share edges. Every nonisolated vertex has both an out- and an in-neighbor. At t_v choose any one out-neighbor u to receive the new edge t_v a_u, and any one in-neighbor w to receive t_v b_w. There is no coordination requirement between choices at different tips. The new edges have the respective old witnesses a_v and b_v, each charges its own old tip arm once, and a base edge of either rail cannot be charged twice: that would require the opposite direction on the same edge in the base orientation. No triangle contains two new edges. Two different tips have no connecting edge and a single tip's targets occupy different rails at **different** indices u,w, so there is no edge between those targets. The repair adds two net edges per nonisolated base vertex and needs no deletion. It recovers the six-spoke prism patch by taking H to be a triangle; it also works for a friendship graph, which need not have any 2-factor.

The same move in an induced patch inside a larger host is valid if every new spoke has no additional exterior witness (or if extra witnesses are separately checked against the cap and each old edge's remaining page). The triangle check involving two new edges depends only on the old induced patch and persists unchanged. No claim that an extremizer supplies such guarded patches is needed.

## Bulk repair using induced matchings rather than the old tip arms

Let N be the number of base vertices, m its number of edges, and Δ its maximum degree. If N≥4Δ²+4Δ, there is a deletion-free cap-two repair adding **4m** edges. Partition the tip indices into two banks of at least 2Δ²+2Δ indices, one for each rail (extra indices can be left unused).

Within a rail, assign each base edge xy to a tip t_v in its bank. Require v∉N_H[x]∪N_H[y], and require the edges assigned to one tip to form an induced matching. Make the assignments greedily. Each edge excludes at most 2Δ labels by the first requirement, since its endpoints are adjacent and their closed neighborhoods overlap in both endpoints. It conflicts for the second requirement with at most 2Δ²−1 other edges, since all such edges touch the union of the two closed neighborhoods. The bank size is larger than their summed count of forbidden labels, so a label is always available.

For each assigned edge xy add two spokes from its tip to the copies of x and y in its rail. Each new spoke gets exactly one page through the other endpoint of its assigned base edge. For a fixed tip, its targets form an induced matching and its old rail neighbor sees none of them. No tip sends to both rails and no tips are adjacent. Thus there are no unwanted new triangles, and each old base edge receives just one extra page. Old rung edges and old tip arms retain their old pages. Doing this on both disjoint tip banks gives 4m new edges.

The two constructions use different resources: the first spends spare pages on old tip arms, the second spends spare pages on induced matchings of old rail edges. Neither is a proof of the unrestricted Erdős #600 gap.
