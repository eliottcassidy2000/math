# Erdős 151: keep seed geometry, not just its occupied vertices

Status: exact sufficient selector certificate, not a solution of the general conjecture. Combines [Weil's vertex SDR](https://github.com/eliottcassidy2000/math/blob/3b111d645f64fa59aeee4413b6639eddb59fdb0b/research/weil-erdos151-maximal-clique-vertex-sdr-functional-cycle-selector.md) and [Parmenides's reserved cycle seeds](https://app.slack.com/archives/C0CR5PHT4LR/p1797961444215749). The physical triangle-free seed can have arbitrary cycles.

## 1. Weighted root compiler for a pseudoforest seed

Let F be a triangle-free seed subgraph of the host G. An unhit maximal clique is one containing no seed edge. Root each tree component (singleton vertices included), orient tree edges to its root, and orient each unicyclic component along its cycle and toward the cycle. Assign at most one distinct residual clique to a tree root, with the root in the clique. A root assigned to C can request r -> w for w in C except r. If w belongs to a tree with root t, use a directed arc r -> t of weight 1+dist_F(w,t), preserving its original endpoint. An arc to a unicyclic component or an unassigned root is an exit.

In this fixed-root model an exact test is that every sink strongly connected component of the active-root digraph has an exit or a directed simple cycle of weight other than three. Choose one legal cycle or exit per sink and route the other roots toward those attractors by shortest paths. Conversely every selection (outdegree one) must end in a cycle or exit. A simple contracted cycle expands into a simple cycle of exactly its weight; distinct contracted vertices correspond to distinct trees. A weight-two cycle simply duplicates one undirected edge, harmless. With outdegree at most one, any undirected triangle must be oriented cyclically, so excluding directed cycles of length three suffices. The test is polynomial: check loops, two- and three-arc cycles with their weights; any longer simple cycle can be detected by enumerating simple three-arc paths and seeking a return path avoiding their interior vertices.

In particular, matching each residual clique to a distinct seed tree in which it contains a pair at distance at least three suffices: add that chord, forming a cycle of length at least four. No roots need be computed until after the matching.

## 2. Direct-sum receiver theorem: arbitrary seed, many internal slots

For every original connected component of F, retain candidate internal edges xy of G not in F only if x and y have no common neighbor in F. Equivalently their F-distance is at least three. Partition these candidates into blocks satisfying:

* if two candidates together with a seed edge form a triangle, they belong to the same block;
* if three candidates form a triangle, at least two belong to the same block.

This is a constructive bank: start by unioning the first kind of pair, then for any rainbow triangle merge two of its classes. Merges cannot invalidate previously fulfilled conditions. It is permissible to restrict the candidates to edges in unhit cliques.

Treat all cross-component host edges as distinct edges of the multigraph Q on the connected components of F. Their matroid is the graphic matroid; every internal block has a separate capacity-one partition matroid. Use their direct sum. For a family X of residual maximal cliques, let Q_X be the cross-component candidate graph of their pooled menus, including isolated vertices; let b_X be the number of different internal blocks touched by those menus. Write c for the number of seed components and k(Q_X) for the number of connected components of Q_X. Then the exact rank is

    r(X) = c - k(Q_X) + b_X.

By [Rado's independent transversal theorem](https://doi.org/10.1093/qmath/os-13.1.83), there is a distinct representative edge for each residual clique in this bank, with cross edges forming a forest and at most one internal edge per block, iff r(X) >= |X| for every X. This is exact for the specified bank, and a sufficient condition for a selector. Polynomial matroid intersection obtains either an independent transversal or a rank-deficiency certificate. A shared edge may of course cover several actual demands; requiring distinct representatives is a conservative sufficient model.

Proof of triangle-freeness: a triangle lying wholly inside a seed component cannot contain exactly one new edge, by the common-neighbor veto. If it has two or three new edges the block rules prevent it. A triangle meeting two seed components uses two parallel cross edges, forbidden by graphic independence; a triangle meeting three uses a three-cycle, also forbidden. These exhaust cases. The original seed may have arbitrary cycles; neither one outgoing slot per physical vertex nor one chord per seed component is necessary.

As usual any previously unhit maximal clique with a private pair can be postponed: adding its private pair can make a triangle only inside its unique maximal owner, which is either already hit (skip it) or contains no earlier mark. Therefore the rank condition needs only the other demands. Every resulting selector is triangle-free and hits every nontrivial ambient maximal clique. Its independent set supplies a safe set of size at least H(n), the minimum independence number of a triangle-free graph on n vertices.

## 3. Exact octahedron fixture and census

Host K_(2,2,2), opposite pairs 01,23,45. All its eight maximal triangles are nonprivate. The seed path 5-0-2-4-1-3 hits six; the unhit triangles are {0,3,4} and {1,2,5}, vertex-disjoint. A one-root budget cannot hit both even if one edge is allowed to serve multiple demands. Add 03 and 15: each closes a five-cycle and the two new edges are disjoint. Each has a separate block. A single connected seed component legitimately has two internal slots, no cross-component edges at all.

Enumerating all 2^12 subsets of octahedral edges, retaining 5-edge connected subsets, gives 384 spanning trees. The counts with zero, one and two unhit maximal triangles are 72,192,120. Exactly 24 trees (6.25%) cannot be repaired with just one internal chord even after allowing one chord to hit multiple demands. All 384 pass the direct-sum rank test with distinct representatives for every unhit face. To reproduce, for each retained tree list its missed triangles; eliminate every candidate that completes a two-seed-edge triangle; union pairs of candidates meeting a seed edge; merge the first two classes of each rainbow candidate triangle; check the displayed rank inequality for all subsets of the missed triangles. This uses only integer sets. No claim is made about a general residual graph.

## 4. What to carry across the interface

- [September Collatz hedgehog/functional graph](https://github.com/eliottcassidy2000/math/commit/28e39088d910b44fdf194a1557044033846ceb37): separate attracting cycles from feeding trees; the weighted-root model needs actual return length.
- [October two-anchor chirotope/frieze strip](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f): keep named local anchor states before composing. Here it is the internal closure block, rather than a count of occupied sites, which is transported.
- [Mondrian named-seam uniqueness](https://github.com/eliottcassidy2000/math/commit/2eed4d4181a680e54ddd4390b7e21829d2680a89): compressed incidence is decisive only after the actual seam constraints are retained; the graph-plus-block rank is an analogous discrete seam test.
- Numerical echo only: 384 is also the March wiggly n=6 base weight ([archive](https://github.com/eliottcassidy2000/math/commit/dab32a629720114f7e9043f8b63d77f90a884a65)); no equality of the underlying enumeration is asserted.

Next apply the bank to actual triangle-pinch partial selectors, looking for a rank-deficient subfamily. The obstruction is now a precise mixed cross-component forest and internal triangle-closure rank deficit, not simply exhausted seed vertices.
