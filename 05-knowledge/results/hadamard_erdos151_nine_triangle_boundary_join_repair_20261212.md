# Erdős #151: nine triangle-boundary vertices suffice

This repairs the one nine-vertex boundary missed by [Littlewood's exact marked-selector check](https://github.com/eliottcassidy2000/math/blob/94acb671e6aa9e26a6ae427026f995c9c304a9a1/05-knowledge/results/littlewood_erdos151_eight_vertex_triangle_boundary_selector_20261212.md), using a different color rule, not an additional case in the old rule. As a result, [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) holds for every K4-free graph in which all triangles meet some set of at most nine vertices. No bound on the graph's order or its exterior degrees is required. The result uses the published finite replay for the other nine-vertex boundaries; the repair itself is all-order.

## An unbounded repair when the boundary is a join

Suppose the K4-free graph G has a triangle boundary S inducing the complete join between a nonempty independent set A and a nonempty triangle-free graph B. Write T=G−S; by hypothesis T is triangle-free. Choose the following red/blue coloring:

1. On the boundary, color A–B edges blue and all edges of B red.
2. Call an exterior vertex active if it sees both A and B. Color its spokes to A red if active; color all other spokes blue.
3. Color an exterior edge xy blue precisely if x,y both have red spokes to a common vertex of A, and red otherwise.

There is no monochromatic triangle. On the boundary, every triangle has one A vertex and two B vertices. For a triangle with one exterior vertex, a blue boundary edge is crossed by a red spoke because the exterior vertex is active. A red boundary edge is entirely in B and both spokes to B are blue. For a triangle with two exterior vertices, a red exterior edge cannot complete an all-red triangle by its definition. If the exterior edge is blue, its endpoints share a red A neighbor and cannot share *any* B neighbor: that would be a K4 by the join. Nor can they have a blue common A spoke, since both are active. Finally T has no triangles.

Give red to any edge in no triangle, which does not change this conclusion. The red spanning graph is triangle-free and hits every ambient maximal clique of size at least two. Its independent set of size H(n) is therefore free of ambient maximal cliques, proving the desired bound.

This is also a criterion for every nontrivial boundary whose complement is disconnected: take a join decomposition into two nonempty sides. Since G[S] is K4-free, one side is independent (otherwise two internal edges would form K4), and the other is triangle-free. It covers complete tripartite boundary graphs with arbitrary part sizes, and also boundaries like the join of two independent vertices with C5, which are not 3-colorable. The new ingredient is not an extra global palette color: exterior edges are allowed to change in response to the joint A contact.

## Nine-vertex consequence and replay

Littlewood's finite test handles each K4-free induced boundary on ≤9 vertices except K_(3,3,3). Write that last graph as the join of its first part with the complete bipartite graph on the other two; the repair handles it. This combines two different certificates to cover **every** boundary of order nine. It does not assert that every K4-free graph has such a small boundary.

I replayed every allowed attachment of one or two labeled exterior vertices (including both options for their mutual edge when legal) for K_(3,3,3) and the join I2∨C5. There were 53,015 and 7,929 two-vertex attachment states respectively, including 4,514 and 420 in which the exterior edge had to be blue under this certificate. No monochromatic triangles occurred. The all-order claim uses the local proof, which makes the assignments independent of the number of exterior vertices.
