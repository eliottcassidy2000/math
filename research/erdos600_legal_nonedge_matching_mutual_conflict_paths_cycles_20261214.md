# Actual Erdős #600 graphs: mutual page conflicts give an endpoint-only cover

A cap-one graph has exactly one triangle on each edge. Call a nonedge legal if it has one or two common neighbors. For **any prescribed matching M of legal nonedges**, the exact largest subset that can be inserted at cap two is a maximum independent set in an explicit graph of maximum degree two. Thus at least ceil(|M|/3) insertions are possible, with no bound on the old maximum degree and no assumption that the old pages avoid new endpoints. This is a degree-free refinement of the protected matching sufficient condition in [Littlewood's progression-cube and support-packing note](https://github.com/eliottcassidy2000/math/blob/7ed0d77b59bef1f653d7727762ea86b551cfffee/research/erdos600_diameter_two_progression_cube_page_reservoir_20261214.md).

## The exact mutual conflict

For an insertion e=uv let P(e) be its common-neighbor set in the old graph. A triangle of the augmented graph uses at most one new edge because M is a matching. Thus legal inserted edges keep exactly their old-page counts (one or two), and the only failure is an old edge gaining two pages.

Two distinct proposals e,f conflict exactly when there are endpoints x∈e,y∈f with
```
xy an old edge,   x∈P(f),   y∈P(e).
```
These conditions are precisely the two new triangles sharing the old edge xy. Conversely an old edge can gain a page from a proposal only if one of its endpoints belongs to that proposal, so any double gain has exactly this form. A one-way page mention is not a conflict. Since P(e) has at most two vertices and the new proposals are disjoint, e has at most two conflicting proposals. The conflict graph is a disjoint union of paths and cycles, computable from at most two candidate partners per proposal by storing the proposal that owns each endpoint. Return alternating vertices on each path (ceil(length/2) vertices for path order length) and all but the closing clash on a cycle (floor(order/2)). Summing yields the exact maximum, including isolated proposals.

The factor 1/3 is sharp for a prescribed matching. Start with the triangular prism on old triangles a₀a₁a₂ and b₀b₁b₂ and matching edges a_i b_i. Put a private vertex on each matching edge to give it its unique old triangle. The three proposals a_i b_(i+1) (indices modulo three) are legal, with pages a_(i+1),b_i. Their conflict graph is a triangle, so at most one of these three can be used. This does not assert that no other repair of this graph exists.

## Endpoint-only obstruction for actual extremizers

Take a cap-one extremizer G and write g=F₂(n)−F₁(n) for the actual same-order edge gap. The graph of all legal nonedges has matching number at most 3g. The endpoints of a maximal matching therefore give a set Z of size at most 6g that meets **an endpoint** of every legal nonedge. In particular for any nonadjacent x,y outside Z, their common-neighbor count in the **original graph** is zero or at least three. The stronger endpoint placement is what the old support cover alone could not give: a large number of potential repairs can read the same page vertices without reusing them as endpoints.

Independently take a maximal disjoint collection of remote-edge supports (old xy and a center at distance at least three from x and y). Their repairs add two edges each, so at most floor(g/2) supports occur. Adjoin their vertices to Z. In the remaining bulk, for each v, the vertices nonadjacent to v with zero old codegree with v contain no old edge: such an edge would give another remote support. The total marked set has size ≤6g+3 floor(g/2). Both assertions are degree-free, though they are only necessary conditions if g is bounded. They do not yet prove those conditions impossible for high-degree nearly regular extremizers.

[Exact replay](./erdos600_legal_nonedge_matching_mutual_conflict_replay_20261214.js): 121 cap-one hosts (including the prism trap) and 102,728 proposed subsets; directly recomputed all codegrees against the mutual-conflict prediction. The mathematical proof, not the replay, handles the unrestricted host in this local matching model.
