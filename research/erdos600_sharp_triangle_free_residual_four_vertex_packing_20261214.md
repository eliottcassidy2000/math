# Exact cap-one four-vertex packing bound, also for a triangle-free leftover

Let G have exactly one triangle per edge. Let U be the union of any maximal vertex-disjoint packing of L induced P₄ or 2K₂ blocks, with L≥1. Then
```
e(G) ≤ 12L²+6L,
```
and this is sharp for every L, even when G−U is triangle-free. In the triangle-leftover case the sharper 12L²+3L+3 from the [marked stripping result](https://github.com/eliottcassidy2000/math/blob/dd99813e99cce51251f14dfc8712f5f0a414cede/research/erdos600_sharp_leading_constant_maximal_four_vertex_packing_20261214.md) still applies. The new step improves its triangle-free-leftover bound 12L²+9L by tracking the rook conflicts between leftover witnesses. It does not settle #600's extremal separation.

## The leftover incidences form a forbidden rook graph

Write T_j for the number of triangles meeting U in j vertices, and assume H=G−U is triangle-free. By the cited maximal-packing classification H is one complete bipartite component plus isolates (possibly edgeless). Let W=|E(H)|. Every leftover edge has its unique witness in U. No marked vertex can witness two different H edges: if it meets a vertex on one shore and two vertices on the other, its contact to the single vertex would lie in two triangles. Thus the witnesses form a marked W-vertex grid indexed by (a,b)∈A×B, where H's nontrivial shores are A and B. In particular T₁=W≤4L and T₀=0.

Two grid witnesses in the same row or column cannot be adjacent in G[U]. Otherwise their common leftover neighbor would give a second triangle on a witness-to-leftover edge already supported by its named H edge. Thus every edge of the rook graph on the W witnesses is a forbidden edge for G[U] and for any subgraph of it.

As in the marked stripping proof, let J be the triangle-free graph on U obtained by deleting one edge of every triangle inside U. Then T₂+T₃=e(J)−T₃. We want e(J)−T₃+W≤4L²+2L.

## If J is bipartite, charge the rook cut

Take parts of sizes 2L−s and 2L+s, with s a nonnegative integer. The rook graph is the Cartesian product of two cliques. Its smallest nonzero Laplacian eigenvalue is min(|A|,|B|) when both shores have size at least two, and W when either shore has size one. In the nontrivial W≥2 case this is at least 2. For any split of the grid witnesses into counts x,y, its crossing rook edges therefore number at least 2xy/(x+y)≥min(x,y). This follows by applying the spectral gap to the indicator minus its mean; no random assignment is needed. Since the larger part of J has only 2L+s vertices, at least W−2L−s of the grid witnesses lie on its other side if that bound is positive, and min(x,y)≥W−2L−s regardless of which side has fewer witnesses. Hence
```
e(J)≤ (2L−s)(2L+s) − (W−2L−s)
    = 4L²−W+2L+s−s² ≤ 4L²−W+2L .
```
For W≤1 the conclusion follows directly from Mantel. This proves the desired bound in the bipartite case.

## If J is not bipartite, the lone equality exception is impossible

Every triangle-free nonbipartite graph on 4L vertices has at most 4L²−2L+1 edges. A shortest odd cycle, of length q≥5, is induced. Outside vertices have at most (q−1)/2 neighbors on it, and the outside graph is triangle-free. Mantel therefore bounds the total by
```
floor((4L−q)²/4)+(4L−q)(q−1)/2+q,
```
maximized at q=5. Equality requires a 5-cycle and a complete bipartite graph with parts of sizes 2L−2 and 2L−3 on the outside vertices. The desired bound follows unless simultaneously W=4L, T₃=0 and J attains this equality.

In that exceptional scenario every vertex of U is a rook witness. Deleting the five cycle vertices from J's vertex set is deleting five edges of the underlying grid graph K_(|A|,|B|). The outside complete bipartite graph in J forces **no** rook edges across its two nonempty sides, so those remaining grid edges must split into two collections with no shared endpoints. If either grid shore has size one, the rook graph is complete, so this is impossible. Otherwise a separation into two collections each containing an edge costs at least |A|+|B|−2 deleted grid edges: assigning every endpoint to a side gives a cut of size x(|B|−y)+(|A|−x)y with 1≤x<|A|, 1≤y<|B|. Its minimum over the rectangle occurs at a corner and is |A|+|B|−2. The case L≥4 has |A||B|=4L≥16, hence |A|+|B|−2≥6, exceeding the five deletions. For L=3 only the 3×4 grid needs attention: in the 2×6 case the complement of the rook graph is itself bipartite. In 3×4 the only cuts of cost at most five isolate a single grid edge on one side (directly check x=1,2 and y=1,2,3); the necessary outside part sizes are three and four, so neither side can be such a component. For L=2 the only non-star grid is 2×4, again with bipartite rook complement. For L=1 a triangle-free J on four vertices is already bipartite. This excludes the equality exception. Multiplying the triangle count bound by three gives the upper edge bound.

## Sharp construction with a grid leftover

On U take K_(2L,2L) with named shores u_i,v_i and delete the diagonal perfect matching u_i v_i. Its L blocks stack the pairs of indices {2j−1,2j}; each is an induced 2K₂. Complete each retained U edge to a triangle with a fresh vertex. In the leftover add the grid H=K_(2,2L), with shores {a₀,a₁} and {b_i}. Complete a₀b_i using u_i and a₁b_i using v_i. Every edge lies in exactly one triangle: only u_i and v_i share the leftover neighbor b_i and they are nonadjacent; each a_s sees only an independent U shore. The other new vertices are isolates in H. The packing is maximal because a complete bipartite graph plus isolates has neither induced P₄ nor induced 2K₂. Thus the edge count is 3[(4L²−2L)+4L]=12L²+6L as claimed.

This is sharp for arbitrary specified maximal packings. The new certificate depends on the actual two coordinates of each leftover witnessed edge; simply counting the witnesses loses the entire 3L improvement.

## The sharp example has larger maximum packing

For L≥2 its maximum packing is exactly 2L+1. A block using exactly one U vertex must contain an H edge: otherwise the remaining three vertices are independent and can only make a star with the one U vertex. Every H edge uses a₀ or a₁, so at most two disjoint blocks use exactly one U vertex; none can use zero. The rest spend at least two, giving the upper bound.

Index the main shores modulo n=2L and write x_(i,j) for the fresh witness of u_i v_j. The n induced paths x_(i,i+2)—u_i—v_(i+1)—x_(i+2,i+1) are disjoint; their witness diagonals have displacements 2 and −1, distinct and nonzero since n≥4. Replace the i=0 path by two induced 2K₂ blocks: one on the edges u₀x_(0,2), a₁b₁, the other on v₁x_(2,1), a₀b₀. The grid assignment excludes all extra cross edges. This gives n+1 blocks, as required. Thus this exact sharpness example for a specified maximal packing does not make the same leading constant sharp for maximum packings.
