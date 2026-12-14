# Triangle-packet cloning forces near-balance when the cap gap is small

This is a simultaneous deletion-and-insertion repair for actual cap-one graphs in Erdős #600. It is complementary to [donor-link cloning with live slots](https://github.com/eliottcassidy2000/math/blob/7cb640dc4f978d8d4bc56135d49fad584de98fdd/research/erdos600_exact_local_clone_matching_with_live_slots_20261214.md), which keeps the receiver's old neighborhood. Here we deliberately empty selected receivers by deleting *whole* old triangles, so all retained spokes of the donor can be copied.

**Single receiver bound.** In any cap-one graph G, two distinct vertices u and w give a graph on the same vertices with one or two triangles on every edge and exact edge gain
```
deg(u) − (3/2) deg(w) − 2·1_{uw is an edge}.
```
In particular if G is an n-vertex cap-one extremizer, and g(n) is the gap to the cap-two extremal edge count, then
```
δ(G) ≥ (2/3)(Δ(G) − g(n) − 2).
```
The inequality is vacuous if the right side is negative. If the extreme degree difference Δ−(3/2)δ grows, this repair alone grows the gap. Conversely, bounded gap would force min and max degree to be comparable on **every** cap-one extremizer, even without assuming sparse neighborhoods or finding a distance-three pair. This does not settle the nearly regular high-degree regime.

**Batch form.** Let W be the vertices to clear and let T(W) be the number of old triangles meeting W. Delete all three edges of every such triangle. The resulting graph G₀ is still cap-one on all remaining edges, and W is isolated, because the original triangles partition the edge set. For each w∈W choose a distinct donor u outside W. Join w to every neighbor of its donor in G₀, and never join two vertices of W. All new triangles are on one receiver and a pair of old neighbors of its donor. The donor link is a matching in G₀, so each new edge has exactly one triangle. An old edge can gain a triangle at only one receiver: the donor would have to be the third vertex of its *unique* original triangle in G₀, and donors are distinct. Thus each retained old edge has one or two pages.

If t_W(u) counts the original triangles through u that met W, then deg in G₀ is deg_G(u)−2t_W(u). The exact gain for the batch is therefore
```
Σ_{chosen donors u} (deg_G(u) − 2t_W(u)) − 3T(W).
```
For fixed W with |W|≤|V\W|, simply take the |W| largest residual degrees outside W. No matching compatibility constraint survives this clearing step. At cap 1+ℓ, donors may repeat up to ℓ times, and the same argument and objective hold with multiplicities. This is exact within the specified clearing-and-cloning operation, not an optimum over all edits.

For W={w}, the cost is 3deg(w)/2. A donor u loses a triangle iff adjacent to w, and then loses exactly one, so the first formula follows. Choose a max-degree donor and min-degree receiver for the extremal consequence; if they coincide in degree, the claimed inequality already holds. The codegree verification and edge-count identity were replayed on 2,880 graph/receiver choices in small edge-disjoint-triangle constructions, including 946 multi-receiver batches.

The proof move uses the same distinction as the [marked link contact census](https://github.com/eliottcassidy2000/math/blob/c1139b556c0d187525fd9cae119ad92c084565a3/research/erdos600_same_order_gain_through_twenty_one_contact_matching_20261214.md): an endpoint can be shared, but its original **triangle packet** must remain identified. It is the uniqueness of the marked page on the *old edge*, not disjointness of all donor neighborhoods, that makes the batch compose.
