# Mixed planar odd-cycle repair with many odd faces

The [three-aspect collision repair](https://github.com/eliottcassidy2000/math/blob/1022ecb0a6a1831215b4c910e7860d46e9fdb67e/research/mondrian-three-aspect-mixed-odd-cycle-repair-and-capacitated-packing.md) has two odd faces per relevant plane component, so it is a shortest path problem. For a general finite plane graph with t odd faces, the exact mixed repair is the cheapest partition of their named faces into **even Steiner blocks**. This gives a fixed-parameter algorithm in t. Neither arbitrary pair matching nor the integral cycle-packing equality survives unchanged.

## Mixed face merge is even connectivity

Work componentwise in the primal graph, with nonnegative vertex and edge deletion costs. Build an undirected auxiliary incidence graph with zero-cost face nodes. Each usable primal vertex is a resource node of its deletion cost, adjacent to all incident faces; each usable primal edge is a resource node of its deletion cost, adjacent to its two sides. Resource nodes may be omitted for forbidden operations. A bridge can have the same face on both sides.

Mark a terminal at each face of odd boundary length, counting repeated edge incidences. After a selected set of deletions, the new faces are exactly the equivalence classes of original faces under the identifications induced by selected resource nodes. This follows locally by crossing a removed edge or moving through the open neighborhood of a removed vertex, and globally by perturbing a path in the new complement to cross only the removed locations. The length parity of a new face is the XOR of the original parities in its class: an edge that is removed has both sides in the class and disappears twice. Surviving bridge incidences are still counted twice. The argument also covers a primal graph disconnected by deletions and the resulting faces with several boundary walks. A plane graph is bipartite iff every face has even boundary parity: sum face boundaries inside any simple cycle for one direction, and decompose closed boundary walks for the other.

Consequently a deletion set repairs iff every connected component of its auxiliary face–resource subgraph contains an even number of terminals.

## Exact optimization

Let W(S) be the cheapest node-weighted Steiner tree spanning a nonempty subset S of terminals, with other terminals allowed on the tree. Then
```
OPT = min over partitions of all terminals into nonempty even blocks S
      of sum W(S).
```
For the lower bound, each connected component of a repair contains an even terminal block, for which its selected nodes cost at least W(S). For the upper bound, take the union of a chosen partition's trees, including the incident face connections of each paid resource. Intersecting trees or trees touching additional terminals merge whole blocks, and whole even blocks remain even under merging. The union cannot cost more than the charged sum. These two directions also justify leaving unrelated Steiner nodes free to occur in several independently optimized trees.

Compute all W(S) together by a node-weighted [Dreyfus–Wagner subset DP](https://web.vu.lt/mif/s.jukna/tropical/Dreyfus-Wagner.pdf). A rooted merge subtracts the root node's weight once, and shortest-path closure charges each entered node but not the source. For each terminal subset, initialize with merges at every vertex, then relax via unrestricted shortest-path closure. The Steiner-tree decomposition at the first branch proves completeness; if two candidate subtrees overlap their union only reduces the counted cost. A second subset DP chooses an even subset containing the least remaining terminal and partitions the complement. Time is O(3^t poly(size)) including binary costs. At t=2 this returns exactly the mixed shortest path.

## Two four-face barriers

- A square wheel (4-cycle plus a hub adjacent to all four rim vertices) has four odd inner faces. Unit-cost hub deletion repairs all of them at once, cost 1. Charging independent pairwise shortest paths would cost at least 2: every operation joining distinct faces has positive cost. The optimal even Steiner block has all four terminals. This is the simultaneous-versus-one-circuit distinction from the [older Petersen seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a91a5ccedb6da8a421905841138534ea9bd9de21/concepts/curvature-and-duality/petersen-global-seam-repair.md), not a reduction to that nonplanar graph.
- In plane K4 with only unit-cost edge deletion, optimum repair cost is 2 (a maximum cut has four of its six edges). Yet no two odd cycles are edge-disjoint: every odd cycle is a triangle and any two triangles share an edge. Thus the integer packing theorem in the two-odd-face model does not extend to four faces.

This concerns a supplied plane comparison graph. It does not assert that any four-center plane graph comes from independent stretch aspects, that paid comparison disabling removes all congruences, or that a repaired bank tiles a square.
