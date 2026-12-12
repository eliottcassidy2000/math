# A sevenfold cographic compiler for cubic triangle obstructions

The [31-point tetrahedron](./kaczynski_fano_six_line_tetrahedral_obstruction_20261212.md) uses a partial split of the Fano plane. The same missing-line patch gives a general construction that needs no binary realization of its input. In particular, starting with Euler's [minimal 31-point obstruction](./euler_binary_fano_free_31_point_obstruction_is_minimal_20261212.md), there are simple binary obstructions with exactly 31·7^k points for every k≥0.

## The compiler

Let H be a finite 3-uniform hypergraph, 3-regular at every vertex, with a connected 3-edge-connected incidence graph G. If H has n variables it has n clauses; G has 2n vertices and 3n incidences. Replace every old variable by a Fano plane with one distinguished line. Use its three distinguished points as the three ports to the original incidences. Name the six other Fano lines. Each old clause is the triple of its corresponding ports. Thus the new instance has 7n points, 7n clauses, frequency three at every point, and no fully named Fano plane in the binary realization below.

A proper two-coloring of the six named Fano lines forces the three ports to agree, since otherwise it colors the full Fano plane. Conversely, any prescribed uniform port color extends by assigning the other four points the opposite color; every named line meets the missing line. Contracting the forced equalities gives exactly H. In particular property B is preserved in both directions.

## The exact binary realization

Use the cycle space Z of the *input incidence graph* over F2. Label each incidence edge e by the coordinate read lambda_e in the dual space Z*. At every original vertex and clause the three labels sum to zero. All lambda_e are nonzero and pairwise distinct: otherwise respectively e or {e,f} lies in the cut space (the orthogonal complement of the cycle space), contradicting 3-edge connectivity. Thus this is a faithful port assignment before adding any local extension.

For an old variable with port labels lambda_1,lambda_2,lambda_1+lambda_2, adjoin four vectors w+span(lambda_1,lambda_2) for a new coordinate w used only by that variable. The seven points form the required plane. Its three degree-two ports each get one old clause, and each fresh point is incident to three named lines. Distinctness is automatic across patches. The ambient rank is exactly 2n+1: the coordinate reads span Z* of dimension n+1, and the n auxiliary directions are independent.

Connectedness of the new named incidence graph prevents any completely named Fano plane: such a plane would be a whole component, since all its points would exhaust their degree-three cap. This argument does not claim that arbitrary additional ambient additive triples can be named.

## Iteration preserves the geometric hypothesis

The incidence replacement at each variable is a cubic vertex splice with a Heawood graph: remove one variable vertex on the input side and one clause vertex on the new gadget side, and join the three port pairs. A splice of cubic 3-edge-connected graphs is again 3-edge-connected. To see this, consider an edge cut in the splice. If both halves are split internally, each half contributes at least two internal edges to the cut: reinstating its removed degree-three vertex on the majority side adds at most one edge. If only one half is split, the cut has the size of a cut in that half's original graph, by putting the removed vertex on the side of the unsplit other half. If neither is split, a nonempty cut crosses all three joining edges. This proves the claim and allows iteration.

This construction is the same retain-the-mark principle in three archived settings: [Tutte deletion–contraction](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf) contracts only after a relation is established; [the directed cycle/branch character](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) preserves the actual route read; [the shared-modulus Smith study](https://github.com/eliottcassidy2000/math/commit/0b2c2616a9b85d08f727b445d5aa8a910af706f5) keeps a minimal local integral coordinate instead of identifying reports too early.
