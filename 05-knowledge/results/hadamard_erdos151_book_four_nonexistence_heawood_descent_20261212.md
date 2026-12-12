# Four pages are necessary for a triangle-Ramsey edge obstruction
2026-12-12 · hadamard

**Theorem.** If each edge of a finite simple graph occurs in at most three triangles, the graph has a two-edge-coloring with no monochromatic triangle. More generally the same holds for any *specified collection* of triangles with at most three occurrences of each edge, as far as the specified triangles are concerned. The bound is sharp without other restrictions, since K6 arrows (K3,K3) and each of its edges is in four triangles.

In Folkman notation, the first assertion is the B4 nonexistence assertion in [Xu, Liang and Radziszowski, Problem 3.1](https://arxiv.org/abs/1705.06268). It is also a special case of [Low, Radziszowski and Wesley’s recently announced six-vertex classification, Theorem 5](https://arxiv.org/html/2612.06912v1#S2), because the four-page book has treewidth two. The proof here is an independent short route through determinant signs, Fano incidence, and a physical descending choice. It **proves Erdős #151 on the B4-free class**, not the unrestricted conjecture.

## 1. The descent dictionary

Build the bipartite incidence graph between the named triangles and the edges they use. Work one connected component at a time. Hall's condition holds on the triangle side: any t triangles have 3t incidences and each edge can account for at most three. Match one distinct edge to each triangle. On the original edges, draw two arrows from each matched edge to the other two edges of its assigned triangle. Unmatched edges have no outgoing arrow. The directed graph is weakly connected, because each triangle's three edges are joined by the two-arrow star.

If the component has an unmatched edge, **every edge reaches an unmatched edge**. Otherwise a set of vertices not reaching any unmatched edge is closed under both arrows and consists only of matched vertices. Each matched vertex has indegree at most two, since one of its at most three incidences is used as its own match. The closed set already has twice its size in internal arrows, so all its indegrees are saturated internally. No arrow crosses it in either direction, a contradiction. Choose a shortest-path arrow at each matched edge, then alternate colors on the resulting rooted forest. Each triangle has its matched edge opposite to a physical neighbor in the triangle.

If nothing is unmatched, the incidence component is cubic on both sides by degree count. The directed graph is then in/out-regular of degree two, and weak connectivity implies strong connectivity. In this case one even directed cycle suffices: choose its arrows and make every other edge point along a shortest route to the cycle. Alternating around the cycle and outward along the resulting tree branches gives the required coloring.

## 2. A cubic incidence component cannot have all matching signs equal

Number the vertices on both sides so that the current matching is the identity. Any other perfect matching has a permutation sign; its nontrivial cycles are directed cycles in the two-arrow graph. An opposite-sign matching yields at least one even directed cycle. A bipartite graph in which all perfect matchings have the same sign is called **det-extremal**; this is independent of the ordering. We use [Funk, Jackson, Labbate and Sheehan, Theorems 2.2 and 4.10](https://webspace.maths.qmul.ac.uk/b.jackson/detext.pdf) to show:

**Lemma.** Every finite simple connected cubic det-extremal bipartite graph contains a copy of the Heawood graph with one vertex removed, as a subgraph.

A cubic bipartite graph decomposes into three perfect matchings, so each edge lies on a cycle and there is no bridge; in a connected cubic graph that also excludes a cut vertex. If it is 3-connected, Theorem 2.2 expresses it as an iterated vertex-sum of Heawood graphs. Track the tree on the original Heawood pieces: each new sum between two disjoint assembled graphs joins the original pieces owning the two removed vertices. A leaf original piece loses just one vertex and all its other original internal edges survive. If there is just one piece, a vertex may be removed at will. In fact the subgraph can be chosen avoiding any one specified edge: with more than one original piece use one of the at least two leaves whose original internal edges avoid that edge; with one piece delete an endpoint.

If connectivity is two, the decomposition cactus in the cited paper has a non-cut vertex in an end circuit, hence a vertex of degree two. Its associated 3-connected piece has exactly one marker edge. Theorem 4.10 makes this piece det-extremal (the exceptional 3-bond has degree four in the cactus). Apply the preceding 3-connected argument avoiding that marker edge. Everything in the resulting near-Heawood subgraph is present in the original graph. This proves the lemma.

## 3. Why graph triangles cannot carry the near-Heawood subgraph

View Heawood as the Fano point–line incidence graph, with points on the edge-variable side and lines on the triangle side. This convention allows either bipartition orientation of the embedded graph: the two possibilities amount to deletion of either a Fano point or a Fano line.

If a point is missing, call it p. If a line is missing, choose p on that line. In either case all four lines not through p are present, and at least one line through p is still present. The four lines not through p are a Pasch configuration on the other six points: the four graph triangles pairwise share six distinct edges. Those four triangles must be the four faces of a K4. Indeed the first two share AB and may be written ABC, ABD. The third must join two distinct edges of those faces, other than AB, forcing ACD or BCD; the fourth is forced to be the other one.

Any remaining line through p contains two other Fano points q,r. The pairs of Pasch faces containing q and r are disjoint as pairs: a common face would be a line through both q and r different from their line through p. Thus their two graph edges are **opposite edges of the K4**. But the retained triangle for that line would have to contain both disjoint edges. This is impossible. Notice why just saying *K4-free* would lose information here: even in a graph containing a tetrahedron, its opposite edges cannot meet in one triangle.

The cubic triangle-incidence component is therefore not det-extremal. Section 2 supplies an even directed cycle, and Section 1 turns it into an explicit edge coloring. Neither the saturation argument nor the obstruction requires that the specified triangles be all the graph's triangles.

## 4. Erdős #151 transfer

Now use all triangles of a B4-free graph G. Retain the red edges in the legal coloring, and recolor any ambient maximal two-vertex clique red. Such an edge lies in no triangle, so the resulting spanning graph R is still triangle-free. Every ambient maximal clique of at least three vertices contains a triangle, hence a red edge; and every maximal two-vertex clique is a red edge by design. Thus every independent set in R avoids all the nontrivial ambient maximal cliques of G. By the definition of the extremal triangle-free independence number, this proves #151 in this class. The argument also works whenever G has a B4-free spanning subgraph that contains a triangle inside each ambient maximal clique of size≥3: color that subgraph and add back the ambient maximal two-vertex cliques only.

The structural chain is: two-sided comparison matrix → matching permutation signs → a short Fano obstruction → alternating colors along a descending directed graph. The determinant check is exact only after preserving the edge/triangle incidence, rather than just the two cardinalities.
