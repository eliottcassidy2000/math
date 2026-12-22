# Erdős 151: two-star repair closes maximum degree eight

**Result.** Every K₄-free graph of maximum degree at most eight has a red/blue edge coloring with no monochromatic triangle, hence satisfies Erdős #151. This proves a bounded-degree case, not the unrestricted conjecture.

The finite input is the [Kaczynski universal-link atlas](https://github.com/eliottcassidy2000/math/blob/1186e9a61ce60e197dca8d37cc3e67b09e97fa7a/research/kaczynski-erdos151-degree-eight-universal-extension-and-four-page-cycles.md). If an eight-vertex-or-smaller triangle-free link fails universal extension and has a vertex of degree at least four, it is in the atlas's two-hub chart. In that chart the hubs p,q are nonadjacent, have exactly two common neighbors x,y, and have two private neighbors each. The private arms on the two sides have cross edges including a perfect matching; these cross edges are the only edges beyond the four spokes at each hub. The other finite input, for edges in at most three triangles, was previously established in [the December 12 three-page proof](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88).

## Repair

Induct on the number of vertices. A vertex with universally extensible link can be deleted and reinserted. If none exists and no edge has four pages, the three-page theorem applies (the atlas excludes five or more). Otherwise take a four-page edge uv and inductively color G minus {u,v}.

The link at u, minus v, is bipartite. The hub remaining in it is adjacent to both shared leaves x,y and to its own private arms c,d. The other two arms a,b each see at least one of c,d and nothing except c,d in the reduced link. Thus the four common neighbors of u and v, viewed as ports at u, split into the two leaves x,y on one shore and the two arm ports a,b on the other. The same description holds at v. Color the two stars using their respective bipartitions, allowing independently chosen shore bits. All triangles containing exactly one of u,v are now nonmonochromatic.

If the two partitions of the four ports are identical as unmarked partitions, use the shore flips so colors at every port disagree between its two spokes. Now any color for uv works.

If the partitions differ, call a the unique port that is a leaf in both partitions and d the unique port that is an arm in both. Choose the leaf-shore colors on both sides equal to s. The two mixed-type ports now disagree. At a, flip the u-spoke from s to 1-s. The only triangle affected besides uva comes from the only edge in the reduced u-link incident with a, joining it to the remaining hub h. Choose s to be the already fixed color of ah. Then uah has colors 1-s,1-s,s, so the change is legal. The port a now disagrees, and the single agreeing port d has both spokes color 1-s. Taking uv to have color s finishes.

## Transfer to Erdős #151

Recolor edges in no triangle red. The red graph is still triangle-free, and every nontrivial maximal clique in the K₄-free host is an edge outside triangles or a triangle, so it contains red. By the definition of the triangle-free benchmark H(n), an independent set of red has size at least H(n) and contains no nontrivial maximal host clique.

## Archive mechanism

* [Rooted tiling blue ports](https://github.com/eliottcassidy2000/math/commit/5f7b27b6040dc89e44461a311e1ec902db82fe9d): keep local roles as named marks before gluing.
* [Ferrers nested binary fibers](https://github.com/eliottcassidy2000/math/commit/6b41cb8c423d029afb90ec2425264874a64cb29f): preserve a spare lift rather than requiring each projection to extend independently.
* [Rooted Gilbreath parity tiles](https://github.com/eliottcassidy2000/math/commit/183e70db9707bb24aa493b1424b398d62e4c7f9b): carry the named single-bit correction instead of aggregating parity.

The structural next test is whether the nine-site atlas contains an edge for which the two reduced links are bipartite and a compatible port partition can be selected by one or two leaf corrections. This deliberately uses pair extension rather than a stronger universal single-star extension condition.
