# Sharp vertex cost for every triangle-free subcubic XOR constraint graph

The [sharp signed-cycle construction](https://github.com/eliottcassidy2000/math/blob/898d0fc4e49e6868a8feb39a5eaa43e1c58326b3/research/chan-pak-folded-xor-cycle-realization-sharp-size.md) extends to any finite triangle-free simple graph G of maximum degree three. For every edge labeling by XOR bits, realize G by marked antipodal orbits of directed triangles, each triangle disjoint from its own mirror. Require exactly one disjointness mode on graph edges and both modes off edges. If G has v vertices, e edges, and μ is the maximum matching size of the graph induced by vertices of degree at most two, then the minimum ambient tournament order is
```
2(3v−e−μ).
```
Both satisfiable and frustrated sign assignments have the same cost.

## Count shared names, not only edges

Each marked triangle takes three distinct antipodal names. Two triangles sharing a name cannot have both compatibility modes, so their pair is an edge of G. No name is shared by three triangles, since that would yield a triangle in G. Every edge shares at least one name. It cannot share three: if one mode remains possible, all signs agree or all are opposite, making the triangles the same mirror orbit (a fixed three-vertex set has at most one directed triangle). Thus an edge has one or two shared names. An edge with two names cannot meet a degree-three vertex, whose three incident edges already spend all its names. Two doubled edges cannot meet a degree-two vertex; degree-one vertices have only one edge. Hence the doubled edges form a matching in the stated induced graph. The number of distinct names is at least 3v−e−μ.

## Attaining the count

Assign one fresh name to every edge and a second name on the edges of a maximum matching in the low-degree subgraph. Fill each triangle to three names with private names. On shared names choose the two vertex signs to agree if the edge forces crossed orientations and to oppose if it forces parallel orientations. Thus every required mode is realized exactly. Two triangles can share an oriented edge prescription up to mirror only at a doubled interface. These interfaces form a matching, so choose the cyclic direction at one triangle freely and use the other direction choice to satisfy the shared edge (or its reflected reversal). Complete all remaining edge orbits freely, preserving the anti-involution. Off-edge pairs share no names and therefore permit both modes.

For a chordless cycle of length ≥4 the expression gives the earlier 2 ceil(3g/2). A cubic triangle-free graph costs 3v ambient vertices: every name is shared and there is no doubling. For example K_{3,3} costs 18 and the Petersen constraint graph costs 30, for any signs. The latter realizes, on one common board, constraints on cycles of several lengths, not just one prescribed parity obstruction. Nothing here asserts that the marked chart's contribution alone determines the full Hamiltonian count or proves Chan–Pak.