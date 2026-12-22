# Erdős #151: triangle-sparse frozen edges, Hall extension at free page three, and exterior rail resets

2026-12-22. This supplies a way around the exterior-triangle veto of [Hardy's cut recoloring](https://github.com/eliottcassidy2000/math/commit/d1085bcde9ea1a220e1f9d160a6952e9c2e84b11) and [Cauchy's sharper one-edge reset](https://github.com/eliottcassidy2000/math/blob/f9bb350a80b0fdd8d2ffef83274516fa0e98cfba/research/cauchy-erdos151-degree-nine-bipartite-rail-one-exterior-edge-repair.md). It extends the prior [literal cubic triangle-family theorem](https://github.com/eliottcassidy2000/math/commit/96c90237) to arbitrary pinned colors under an explicit bipartite matching condition.

## 1. Partial coloring theorem

Let T be a family of literal triangles of a finite simple graph H. Pin the colors on a set F of edges. Require every triangle in T to have at most one pinned edge. The number of triangles of T containing any **free** edge is at most three (no cap on pinned edges). Suppose the bipartite incidence graph from triangles to their free edges satisfies Hall: the union of free edges of every triangle subfamily has cardinality at least the number of triangles in that subfamily.

Then EVERY assignment of colors to F extends to an edge coloring avoiding a monochromatic triangle in T.

Proof: match every triangle to a distinct free representative edge. A matched representative of a triangle with one pinned edge is assigned the opposite color to that pinned edge; this satisfies its triangle independently of the other free edge. Treat these representatives and all unmatched free edges as roots, with the latter colored arbitrarily.

Every remaining representative belongs to a completely free triangle; direct two arcs from the representative to the other two edge variables in its triangle. Each variable has indegree at most two in this dependency graph, because a matched variable is used in its own triangle and at most two others. (An unmatched root may have indegree three, which is harmless.) Every nonroot has outdegree two.

Consider a terminal strongly connected component containing no root. Its two arcs per vertex stay inside the component, so counting arcs forces every vertex there to have indegree exactly two internally. Every vertex is matched here and is used in exactly three triangles of T; there are no incidences with any other triangle. This is an actual connected cubic triangle family, not arbitrary signed NAE3. The all-three-page literal triangle-family theorem (the Heawood forbidden-fragment proof in the cited prior note, section 3) supplies a two-coloring of that family avoiding monochromatic triangles. Use every variable in this component as an additional root.

Every variable now has a directed path to a root (each terminal SCC contains a root or is newly solved). Choose a shortest such path and assign nonroot variables in increasing distance, each opposite the color of its chosen successor. Its matched triangle then has an unequal pair. Root triangles were satisfied directly, and the isolated cubic families stay satisfied. This completes a physical coloring, including arbitrary originally pinned colors.

No reliance on a projected triangle having the same variable occurrences as the physical graph is made: the exceptional saturated SCC consists of actual triples of adjacent graph edges. If a pin is absent from T it imposes no restriction.

## 2. Two explicit easy Hall tests

Write w(e)=sum over incident triangles containing free edge e of 1/k_T where k_T is the number of free edges of that triangle (2 or3). If w(e)<=1 for all free edges, then every triangle sends total one unit to its free neighbors and each receives at most one; Hall follows by summing over any triangle subset.

In particular:
- If all free edges have page at most two, Hall holds regardless of how many triangles contain a pinned edge.
- If free edges have page at most three, require only that those of page three never occur in a triangle with one pinned edge. The remaining two-page variables can participate in two such triangles. This is a simpler sufficient condition than running a matching algorithm.

The actual Hall criterion is broader, e.g. it may permit a three-page free edge touching a partially pinned triangle if other free edges absorb the excess. Conversely Hall can fail. We make no claim that it is necessary for extension.

## 3. Restore the exterior reset, even with exterior triangles

Let G be K4-free and K an induced triangle-free graph of center vertices, with G-K=H. For each center assume the graph induced by its outside neighbors is bipartite. Suppose each center-edge has at most three common outside neighbors (a rail port of size <=3).

Choose a set S of center vertices such that K-S is a forest. Pin the edges in H that occur in any exterior link of a center in S, and call their union F. Assume each triangle of H contains at most one edge of F and the free-edge page cap and Hall conditions in Section 1 hold for all triangles of H. Then G admits a coloring with no monochromatic triangles.

Indeed pin every edge of F to 1 and use Section 1 to choose a compatible exterior coloring. At each center of S give every spoke the bit 0, so all its link triangles are satisfied and all its rail ports are constant. Every rail touching such a center is now free of contradictory color demands. For every other center choose a proper bipartite coloring of its entire exterior link as a spoke word, and its complement; either is legal regardless of the chosen exterior edge colors. On a rail with at most three common outside vertices, for any fixed word at one endpoint at least one of the two complementary choices at the other is compatible: if both fail, the paired words would require witnessing all four bit pairs 00,01,10,11 on four distinct common vertices. Thus assign the remaining center phases along the forest from arbitrary roots. Finally color every center edge by its common exterior triangle demand if any (otherwise freely). There are no all-center triangles by hypothesis. All physical triangles are nonmonochromatic.

For the original chordless cycle choose ONE center in S. Then the pin condition is automatic: if an exterior triangle had two edges lying in the link of that center, all three of its vertices would be neighbors of the center, making a K4. So the result proves the chordless cycle reduction with arbitrary exterior triangles under the free-page/Hall criterion, and no global degree bound. This is the sought alternative to checking whether one exterior edge flip is vetoed by other exterior triangles. It recolors the exterior rather than claiming to extend every given exterior coloring; Euclid's frozen-boundary counterexample remains valid.

It also handles multiple cycles, including chorded center graphs, whenever a suitable feedback vertex set has a triangle-sparse union of exterior link edges and passes the Hall test.

## 4. Three history transfers

- [July AMM forward-degree Hall cut](https://github.com/eliottcassidy2000/math/commit/534e6960ff7698217fe0b14fd8523c7d5a418d49): route to actual available capacity rather than treating every cell as a generic count. Here triangle-to-free-edge matching is the precise routing condition; we do not import the AMM asymptotic claim.
- [July S128c135 tournament SCC decomposition](https://github.com/eliottcassidy2000/math/commit/91f1d3b30c79c6130dc722769592a8ee3c64ef7c): isolate the strongly connected obstruction before propagating through a directed dependency graph. Here saturation forces the remaining rootless terminal SCC to be an actual cubic triangle family, allowing a literal graph theorem.
- [June S15 relation-code marginal matching](https://github.com/eliottcassidy2000/math/commit/0f9d8ceeb4445daa2c9569b5c01224bd2c4e96df): distinguish an abstract relaxation from constraints on one named physical relation. Here the triangle-free Hall match selects actual free edges, and every later chosen successor is itself an edge of the matched triangle.

The missing general #151 step is to find an admissible pinned reset set or an exterior recoloring beyond the page-three/Hall regime, not merely prove every frozen boundary reducible. In a K4-free graph this is a sufficient triangle-edge selector theorem, not a resolution of the unrestricted conjecture.
