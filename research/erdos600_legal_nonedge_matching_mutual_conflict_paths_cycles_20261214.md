# Actual Erdős #600 graphs: a shared cover for positive- and zero-codegree repairs

A cap-one graph has exactly one triangle on each edge. Call a nonedge legal if it has one or two common neighbors. For **any prescribed matching M of legal nonedges**, the exact largest subset that can be inserted at cap two is a maximum independent set in an explicit graph of maximum degree two. Thus at least ceil(|M|/3) insertions are possible, with no bound on the old maximum degree and no assumption that the old pages avoid new endpoints. This independently replays the archived matching rule and complements the protected matching sufficient condition in [Littlewood's progression-cube and support-packing note](https://github.com/eliottcassidy2000/math/blob/7ed0d77b59bef1f653d7727762ea86b551cfffee/research/erdos600_diameter_two_progression_cube_page_reservoir_20261214.md).

## The exact mutual conflict

For an insertion e=uv let P(e) be its common-neighbor set in the old graph. A triangle of the augmented graph uses at most one new edge because M is a matching. Thus legal inserted edges keep exactly their old-page counts (one or two), and the only failure is an old edge gaining two pages.

Two distinct proposals e,f conflict exactly when there are endpoints x∈e,y∈f with
```
xy an old edge,   x∈P(f),   y∈P(e).
```
These conditions are precisely the two new triangles sharing the old edge xy. Conversely an old edge can gain a page from a proposal only if one of its endpoints belongs to that proposal, so any double gain has exactly this form. A one-way page mention is not a conflict. Since P(e) has at most two vertices and the new proposals are disjoint, e has at most two conflicting proposals. The conflict graph is a disjoint union of paths and cycles, computable from at most two candidate partners per proposal by storing the proposal that owns each endpoint. Return alternating vertices on each path (ceil(length/2) vertices for path order length) and all but the closing clash on a cycle (floor(order/2)). Summing yields the exact maximum, including isolated proposals.

The factor 1/3 is sharp for a prescribed matching. Start with the triangular prism on old triangles a₀a₁a₂ and b₀b₁b₂ and matching edges a_i b_i. Put a private vertex on each matching edge to give it its unique old triangle. The three proposals a_i b_(i+1) (indices modulo three) are legal, with pages a_(i+1),b_i. Their conflict graph is a triangle, so at most one of these three can be used. This does not assert that no other repair of this graph exists.

## Joint degree-free obstruction: one cover for legal pairs, remote edges, and zero triangles

The path/cycle rule, sharp prism, and endpoint cover for legal pairs already appear in [the earlier low-codegree matching note](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/research/erdos600_low_codegree_repair_matching_20261213.md); the replay here independently checks them. **The joint extension** is that the same 6g cap also excludes both remote old edges and zero-codegree triangles in the bulk.

In addition to a remote support (old edge xy and a vertex v at distance at least three from both endpoints), call a triple silent if its pairs are all nonedges of old codegree zero. A remote support adds the two spokes and spends one page on xy. A silent triple adds its three edges without spending any page on an old edge. Choose a maximal vertex-disjoint collection of these two kinds, with r remote supports and z silent triples. On the remaining vertices take a maximum matching of legal pairs of size ν, using their old pages even if those pages lie in the supports.

All these repairs are compatible after selecting a maximum independent subset of the legal matching. New edges from different supports or matching endpoints cannot lie together in a triangle because their endpoint sets are disjoint. A remote spoke or a silent edge has no old common neighbor. The only old edges receiving pages from the remote/silent repairs are the remote targets xy lying wholly in a support. No inserted legal pair outside the supports can spend a page on such an edge: the old edges of its triangles each touch an endpoint of the legal pair. Therefore
```
2r + 3z + ceil(ν/3) ≤ g .
```
Delete the support vertices and the endpoints of the legal matching. The marked set has size at most
```
3r+3z+2ν ≤ 6g−9r−15z ≤ 6g.
```
In the remaining bulk all nonedges have codegree zero or at least three (codegrees are still measured in the original G); every zero-codegree neighborhood contains no original edge; and the graph of zero-codegree pairs is triangle-free. In particular two vertices in a common zero-codegree neighborhood must be nonadjacent and have old codegree at least three. This combines the [prior endpoint cover](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/research/erdos600_all_caps_low_codegree_endpoint_cover_20261213.md) with both sorts of zero-contact repair, rather than imposing three unrelated covers. It also explains the [norm-lift example](https://github.com/eliottcassidy2000/math/blob/d4d71c0884555891cf31f27e7c12135e0c21c094/research/ramanujan_erdos600_quadratic_norm_lift_vertical_batch_20261214.md): despite the absence of legal single repairs and remote edges, its vertical triples are silent and can be packed. Nothing yet forces an unbounded packing or violates the joint conditions on an actual extremizer.

[Exact replay](./erdos600_legal_nonedge_matching_mutual_conflict_replay_20261214.js): 121 cap-one hosts (including the prism trap) and 102,728 proposed subsets; directly recomputed all codegrees against the mutual-conflict prediction. The mathematical proof, not the replay, handles the unrestricted host in this local matching model.
