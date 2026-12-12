# A K4-free triangle-Ramsey graph must have maximum degree at least nine

**Theorem.** Every finite K4-free graph of maximum degree at most eight has a two-edge-coloring with no monochromatic triangle. Therefore every K4-free graph satisfies Erdős #151 whenever H(n)≤9: a larger degree already supplies an entire safe neighborhood. In particular this handles the K4-free lane at order 36. The unrestricted conjecture remains open.

Suppose otherwise and take an edge-minimal (3,3)-Ramsey subgraph G without isolated vertices. By [Bikov's Theorem 8.2](https://arxiv.org/pdf/1604.03716#page=19), G is 8-regular and every link is one of the seven marked eight-vertex graphs in his Figure 13. The triangle hypergraph of G has graph edges as variables. Any minimal non-2-colorable subfamily of its triangles uses every variable, since otherwise G minus an unused edge would still arrow. Thus [Seymour's minimal non-2-colorable hypergraph theorem](https://doi.org/10.1093/qmath/25.1.303) gives at least |E(G)| triangles.

The seven links have at most 12 edges, and the sum of link edge counts is three times the triangle count. As |E(G)|=4|V(G)|, equality follows and every link has exactly 12 edges. Only two of Bikov's links do: the Wagner graph (all degrees three), and the following link J, transcribed as graph6 G?rF`w in [the previous local-link audit](https://erdosproblemaday.com/day/151-k10-the-core-is-locally-wagner):

    edges(J) = 04 05 06 14 15 16 26 27 36 37 47 57
    degrees =  3  3  2  2  3  3  4  4

In J the two degree-four vertices are nonadjacent, and a degree-two vertex is adjacent exactly to those two degree-four vertices.

## The two ends of a book cannot disagree

If a link J occurred, some edge vu would have exactly two pages (the book size equals the neighbor's degree in the link). Both v and u then have link J, since Wagner has only degree-three vertices. Choose either page w on vu. In the link at v, u has degree two and is adjacent to w; hence vw has four pages. Symmetrically uw has four pages. Now w also has link J, and v,u are its two degree-four neighbors. Yet vu is an edge, contradicting nonadjacency of those neighbors in J.

Thus **every book has exactly three pages**. Apply [the three-page K4-free coloring theorem](https://github.com/eliottcassidy2000/math/blob/95c3efcbc81cbb4c01e9ab8dbe70942cd303da24/research/lagrange_erdos151_three_page_triangle_core_20261212.md), whose external input is [Choi–Kwon–Park, Lemma 5.5](https://arxiv.org/pdf/2609.33902#page=16). In this regular case the triangle–edge incidence graph is cubic and bipartite, and has girth at least eight because a 6-cycle would imply a K4. The determinant-extremal cubic obstruction has a 6-cycle, so the triangle family is 2-colorable. Contradiction.

This eliminates the exceptional link by a single triangle and the equality-case accounting. The earlier audit needed small exceptional sets for the same link exclusion at a particular finite Ramsey plateau; the book-label check here uses no such bound. To transfer back to #151, recolor all lone edges red. The red graph stays triangle-free and meets every nontrivial maximal clique in an edge, so one of its independent sets realizes the required safe set. The proof does not handle a minimal core with degree-nine vertices.
