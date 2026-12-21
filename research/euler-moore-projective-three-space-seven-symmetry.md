# The projective 3-space extreme allows at most one seven-direction

Assume a 400-point maximum coclique in a hypothetical degree-57 Moore graph has valence 400 in the [maximum-coclique equality graph](https://github.com/eliottcassidy2000/math/blob/8a4ad89cc34e7e4d8ae347c89171eacaccabcced/research/moore57-maximum-coclique-equality-graph-local-design.md#degree-400-in-the-equality-graph-is-equivalent-to-a-projective-3-space). Its points and all 2,850 exterior line labels then form PG(3,7). Its setwise stabilizer acts faithfully on the projective points, because every line vertex is determined by its eight incident points. The action is by collineations, hence by PGL₄(7) (the prime field has no field automorphisms).

Every element of order seven lifts to a unipotent I+N, since its seventh power is scalar and that scalar has a seventh root in F₇. Count fixed projective points (eigenlines) and fixed projective lines (invariant 2-subspaces):

| Jordan sizes | Points | Lines | Total |
| --- | ---: | ---: | ---: |
| 2,1,1 | 57 | 106 | 163 |
| 2,2 | 8 | 57 | 65 |
| 3,1 | 8 | 8 | 16 |
| 4 | 1 | 1 | 2 |

For type (2,1,1), every invariant 2-space is either within the fixed plane or contains the 1-dimensional image; these two families have size 57 each with 8 common lines. For (2,2), K=ker N=im N is 2-dimensional. Apart from K itself an invariant 2-space has intersection a line U in K and lies in N⁻¹U. The quotient N⁻¹U/U is 2-dimensional, and seven choices outside K/U are available for each of the eight U. For (3,1), only U=ker N∩im N is possible for such a nontrivial intersection, giving seven choices plus K itself. For a single Jordan block its invariant spaces of each dimension are unique.

The induced fixed-vertex graph is triangle- and square-free, and contains the unique common neighbor of each pair of nonadjacent fixed vertices. Such a graph is regular unless it is a star: writing M for adjacency and D for the degree diagonal, M²+M=J+D−I implies by the commutator that nonneighbors have equal degrees. If the complement is disconnected, triangle-freeness makes the graph complete bipartite, and square-freeness makes it a star. For all three nonregular Jordan types in the table, a fixed point with at least two fixed lines lies on a pointwise fixed line, which has eight fixed points. So the fixed graph is not a star. For type (2,1,1) choose the transvection center and any line through it in the fixed plane; for the other two choose U in K with one of the extra invariant lines and the line K itself.

A regular such graph on 163 or 16 vertices violates the radius-two count n=d²+1. On 65 vertices one needs degree eight, and the two irrational eigenvalues of x²+x−7=0 have equal multiplicities, contradicting trace zero. So only Jordan type (4) can occur.

Finally a 7-subgroup conjugates into the upper unitriangular Sylow subgroup (its order 7⁶ is the full 7-part of PGL₄(7)). A nonidentity upper unitriangular element has a single block of size four only if all three first-superdiagonal entries are nonzero, since N³ has their product as its sole possibly nonzero entry. The first-superdiagonal entry in position (1,2) is an additive homomorphism on this unipotent group. Its restriction to the stabilizing subgroup must therefore be injective, so the subgroup has order at most seven. An element of order seven, if present, fixes just an incident point–line edge in the full graph.

This excludes projectively equivariant constructions using any larger 7-group. It does not rule out a compatible spread family with little symmetry, the maximal equality face, or the Moore graph.
