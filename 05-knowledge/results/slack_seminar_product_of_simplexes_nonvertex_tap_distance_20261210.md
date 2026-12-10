# A single extra tap raises the tied distance on every product of simplexes

The [simplex classification](slack_seminar_simplex_fixed_tap_exact_first_distance_gap_20261210.md) and [parallelotope theorem](slack_seminar_parallelotope_interior_first_distance_gap_20261210.md) combine for triangular prisms, products of two triangles, and all lattice products of simplexes. The extra tap need not be strictly interior: it may lie on any proper face, provided it is not a vertex.

**Theorem.** Let \(P\) be a lattice polytope rationally affinely equivalent to a Cartesian product of simplexes of positive dimensions \(d_1,\ldots,d_s\), with \(\sum_i d_i\ge2\). Choose one nonzero global coefficient at each vertex and one more at any nonvertex lattice site of \(P\). Over every field, the least support size of a nonzero Laurent multiple is
\[
1+\#\mathrm{Vert}(P)=1+\prod_i(d_i+1).
\]
There is no assumption on the characteristic or on the nonzero values of the coefficients.

## Proof

Clear denominators in rational product coordinates. This injective monomial map preserves tap counts and divisibility, so it suffices to rule out a word with the vertex count in standard product coordinates. The Newton polytope of a multiple has a normal fan refining that of \(P\) (the Newton polytope is a Minkowski sum). Each full-dimensional cone of \(P\)'s normal fan contains at least one refined cone. If a multiple has just \(\#\mathrm{Vert}(P)\) terms, there can be no subdivision, and all its terms are vertices. The identical fan then forces its polytope to be another Cartesian product of the same simplex shapes: the facet normals lie in individual factor blocks, so the facet inequalities split into independent simplex systems in those blocks.

Choose a block in which the extra tap is not a vertex. Such a block exists since vertices of a product are exactly tuples of vertices.

* If that block has dimension at least two, absorb all other variables into the rational-function coefficient field. The hypothetical multiple becomes a vertex-only simplex word; the stencil is a simplex word plus one nonvertex. By the simplex classification a divisor with that same simplex fan must be a power of a primitive simplex word in positive characteristic, and a simplex word itself in characteristic zero. A Frobenius power has only vertices. Any other power in positive characteristic has at least one extra exponent on **each** simplex edge: write the exponent \(k=p^a k_0\), \(k_0>1\) prime to \(p\), and on an edge its first coefficient after the Frobenius step is \(k_0\) times a nonzero product. There are at least three edges, so it cannot have just one extra tap.
* If that block is an interval, the extra tap is strictly between its endpoints. Retain its variable and one standard coordinate from any other positive-dimensional simplex block. Such a coordinate on the other factor's vertices has just its two extremal values. After absorbing the remaining variables, the projected multiple is a four-corner rectangle. The projected stencil has the four corners and a single noncorner tap, with strictly intermediate coordinate on the interval axis. The all-field rectangle classification again rules this out: a separable positive-width divisor cannot have prime support size five, and a non-Frobenius power of a primitive nonseparable rectangle creates extra terms on every edge.

In both reductions grouped coefficients are nonzero: different original monomials in a fiber of a coordinate projection are different Laurent monomials in the discarded variables, not equal scalars. This proves the lower bound; the stencil itself supplies equality.

## Simultaneous integral constructions

With all coefficients set to one, the very same reading matrix works in every field. In total lattice dimension \(d=\sum_i d_i\), taking \(r\) simplex-lex translations and bounding the shadow by \(A+k\Sigma_d\) for a fixed integer \(k\) gives \(r+O_P(r^{1-1/d})\) output locations. This is a common integral matrix, not a separate coefficient choice for different primes.

Examples:
* triangular prism: six vertices, exact distance and arity **7** in dimension 3;
* product of two triangles: nine vertices, exact distance and arity **10** in dimension 4;
* triangle times square: twelve vertices, exact distance and arity **13** in dimension 4.

Thus factorizing a corner count yields exact tied distances that are not available from a single simplex or a single cube in that dimension. If incidences are varied independently instead, the extra tap still buys nothing beyond the original vertices.
