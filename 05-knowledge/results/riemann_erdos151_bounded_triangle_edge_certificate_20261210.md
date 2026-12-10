# A triangle-free replacement for graphs with at most two triangles per edge

In [Erdős–Gallai problem 151](https://www.erdosproblems.com/151), let τ(G) be the least number of vertices hitting every maximal clique on at least two vertices, and let H(n) be the minimum independence number of a triangle-free graph on n vertices.

**Proved class.** If every edge of G is in at most two triangles, there is a spanning triangle-free subgraph F of G such that every nontrivial maximal clique of G contains an edge of F. Consequently τ(G)≤τ(F)≤n−H(n). More generally the conclusion holds for arbitrary substitutions of nonempty modules into a connected quotient with at least two vertices and at most two triangles per edge. The actual substituted graph may have edges in arbitrarily many triangles.

The graph certificate has no Ramsey estimates or unproved optimization steps. It reduces to one bipartite matching.

## Select some but not all edges in each triangle

Build an auxiliary graph with a vertex for each triangle of G. An original edge in two triangles gives an auxiliary edge joining their two vertices; an original edge in exactly one triangle gives a loose half-edge at that vertex. Each triangle vertex has exactly three incidences. Take two copies of this graph and pair each loose half-edge with its counterpart in the other copy. The result is a finite 3-regular multigraph, without loops. Parallel edges cause no problem; they distinguish the original edges.

Any finite cubic multigraph has a subgraph of vertex degrees between one and two. To see it, form the bipartite double cover with left and right copies of every vertex and both directed copies of each edge between the two parts. This is 3-regular bipartite, so Hall's condition follows by counting incidences and gives a perfect matching. Interpret that matching as one outgoing and one incoming edge at each vertex of the original multigraph. Keep the undirected edges that occur at least once, including an edge just once if both directions occur. Each vertex has degree one or two.

Apply this to the auxiliary multigraph. Read the chosen incidences in the first copy, counting a paired half-edge if its cross-copy edge was chosen. These incidences give a consistent choice of original triangle edges: an edge shared by two triangles was chosen as a single edge of the first copy, so its two readings agree. Each triangle has at least one and at most two chosen edges.

Finally take F to consist of the chosen triangle edges and every edge of G not in any triangle. Every triangle in F would be a triangle of G with all three edges selected, so F is triangle-free. A maximal 2-clique is an edge in no triangle and is kept. Every larger clique contains a triangle and hence one chosen edge. Any vertex cover of F hits all these maximal cliques, proving the inequality. For a weighted vertex cost the same certificate gives τ_weight(G)≤τ_weight(F).

## Arbitrary modules over a certified quotient

Let Q be connected, have at least two vertices, and satisfy the two-triangles condition. Replace each vertex v of Q by an arbitrary nonempty graph G_v, with a complete join between two modules exactly when their quotient vertices are adjacent. From the certificate F_Q above, build a spanning subgraph F of the substitution by making each module independent and keeping complete joins only on the edges of F_Q. A triangle in F would use three different modules and project to a triangle of F_Q, so it is impossible.

Every maximal clique in the original substitution projects to a maximal clique of Q: an extra quotient vertex adjacent to its whole projection would supply an extra vertex in the original clique. The projected clique has at least two vertices since Q is connected and nontrivial. It contains an edge of F_Q, so any original clique with that projection contains the corresponding edge between its two chosen module representatives in F. Thus the same spanning certificate handles all the substitutions. In particular it handles arbitrary modules over K₄, where every quotient edge lies in exactly two triangles and the substituted graph itself has no such bound.

The unrestricted Erdős–Gallai problem is not proved here. A concrete next boundary is to decide how much one can relax the triangle-edge incidence bound while still producing this stronger spanning certificate.
