# Smallest endpoint relations force incidence geometry

Conditional on a degree-57 Moore graph, write A for adjacency. The nearer affine kernel is ker(A+8I), and the farther is ker(A−7I). For a nonzero integral relation z in either kernel, let S be its positive coefficient mass (and also its absolute negative coefficient mass, since z has sum zero). Then:

* In the nearer kernel, S≥57. Equality is equivalent, up to sign, to the indicator difference of the point and line shores of a projective plane of order seven embedded by its incidence graph.
* In the farther kernel, S≥50. Equality is equivalent, up to sign, to the indicator difference of two disjoint Hoffman–Singleton subgraphs with no edges between them.

In particular no nonidentical depth-five dyadic address pair can coincide in either endpoint embedding. Depth six suffices for ordinary coincidences by the [mass-63 construction](./moore-dynkin-endpoint-affine-relations-63-64.md), so this direct-address depth is sharp. This does not establish a six-versus-seven lower bound for arbitrary positive-tie certificates.

## Weighted two-neighborhood argument

Flip signs if necessary so a vertex u of maximal absolute coefficient has positive coefficient a.

For eigenvalue −8 let B be the total absolute value of the negative neighbors of u, and q their number. Then B≥8a, q≤B, and a≤floor(S/8). At each such neighbor v, the total positive neighbor weight is at least 8|z_v|. Summing counts u q times and any other positive vertex at most once (no 4-cycle). Thus

    S ≥ a + 8B − qa ≥ a + (8−a)B.

If S≤57, then a≤7, so S≥a+8a(8−a). For a=1 this is 57, and throughout 2≤a≤7 it is strictly above 57 (check the minimum at an endpoint of this concave quadratic).

For eigenvalue +7 let B be the total positive neighbor weight of u, and q their number. Then B≥7a and a+B≤S, hence a≤floor(S/8). From each positive neighbor v count total positive neighbor weight at least 7z_v. These second neighbors are disjoint from the first layer by no triangles, and do not repeat outside u by no 4-cycles. It follows that

    S ≥ a + B + 7B − qa ≥ a + (8−a)B.

If S≤50, then a≤6 and S≥a+7a(8−a), equal to 50 at a=1 and strictly larger on 2≤a≤6.

## Equality and converse

Equality in either case implies entries in {−1,0,1}. In the −8 case, apply the first bound at every marked vertex, flipping signs as needed. The opposite-sign degree must be exactly 8 (a higher B already exceeds 57), with same-sign degree zero by the eigenvector equation. Each same-sign shore has 57 vertices. Any pair of vertices there occurs at most once as a pair of neighbors, and the other shore contributes 57 binom(8,2)=binom(57,2) such pairs. Thus each pair on a shore meets exactly once across incidence, giving the projective plane of order seven. Conversely for such an incidence graph, every outside vertex has at most one neighbor of each sign because same-sign pairs already have a common neighbor inside. Each of the 57·49 nonincident cross pairs is at distance two and must have its unique common neighbor outside. Those witnesses use up all 57·49 edges from either shore to the outside, so each outside vertex sees the two signs equally. The indicator difference is an eigenvector.

In the +7 case apply the second bound at every marked vertex. Same-sign degree is seven, cross degree zero. Each shore has 50 vertices and girth at least five, so its radius-two Moore tree covers it, giving a degree-seven Moore (Hoffman–Singleton) subgraph. Conversely, outside any such subgraph, a point has at most one neighbor inside it: an internal pair at distance one would make a triangle, and an internal pair at distance two would make a 4-cycle. With two nonadjacent-to-each-other shores, all 50² cross pairs have a common outside neighbor. As there are exactly 50·(57−7)=50² edges leaving each shore, outside signs balance exactly. Thus the indicator difference is an eigenvector.

For a depth-five equality, clear the denominator 32 in the two lists. Their nonzero integral difference has S≤32, contradicting either lower bound. The proof concerns coincidences, not arbitrary positive-distance ties. It neither constructs nor disproves the ambient Moore graph.
