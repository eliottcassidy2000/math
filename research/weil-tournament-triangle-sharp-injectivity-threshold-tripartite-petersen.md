# Sharp injectivity threshold: only tripartite and Petersen blow-ups disappear

The [triangle-bank puncture bound](./weil-tournament-triangle-omission-degree-for-mixed-fault-distance.md) controls full minimum distance when n≥3q+3. The [six-sheet Steiner construction](https://github.com/eliottcassidy2000/math/blob/7aeaca0eada3c2d1d612dbb426d68b57402643ba/research/littlewood-tournament-31-six-disjoint-power-steiner-banks.md) realizes bounded overlap. For the simpler question of injectivity there is a sharp threshold with an exact equality classification.

Fix n labeled vertices and omit triangle addresses with omission degree at most q per edge. If **n>3q** then the remaining triangle parity reads always identify all switching states. At n=3q, the only possible **nonzero difference supports** made invisible are:

1. All rainbow triples of a partition into three groups of q.
2. If q is even, the six-block blow-up of the six-vertex projective/Petersen triangle pattern, with all six blocks of size q/2.

Every such support is realizable, and its edge degrees are q or zero, so omitting the support really makes that difference invisible. The classification is for parity of reference arc-flips, not cyclic-triangle counts. It classifies invisible state differences, not every possible extension of an omission family.

## Tetrahedral equality

Write F for the active triangles in a difference word. On any four vertices the number active is even. For one active triangle abc, each outside vertex requires at least one more active triangle in its tetrahedron. The sum of active degrees on ab, ac, bc is therefore at least 3+(n−3)=n. If all active triangles are omitted, the sum is at most 3q. This proves injectivity for n>3q. At equality every edge appearing in an active triangle has degree q, and no tetrahedron can have all four triangles active (it would make the degree sum strictly larger).

Choose an anchor z and let G on the other vertices have edge xy when zxy is active. Vertex degree in G is the active degree of zx, so it is q or zero. The tetrahedral equation determines all other triples as parity of the edges in G. If G contains a triangle, it creates an all-active tetrahedron with z. If G has an induced 2K2, it creates an all-active tetrahedron without z. Thus G is triangle-free and induced-2K2-free.

Conversely, for a triangle-free G an all-active four-set away from z would contain exactly a 2K2: every triple needs exactly one edge, so counting across the four triples gives two edges, and they cannot meet. This also verifies the no-four-active condition for the two families below.

## Classifying the anchor graph

If G is bipartite, it has at most one nontrivial component, since two independent components with edges form an induced 2K2. In that component, neighborhoods on either side are nested: incomparable neighborhoods give an induced 2K2 using exclusive neighbors. Because all positive degrees are q, these neighborhoods must be identical within each side. Hence the component is K_(q,q), with all other vertices isolated. Include z in the isolated group; it has size q since n=3q. The induced parity pattern then consists exactly of the three-group rainbow triples.

If G is nonbipartite, take a shortest odd cycle. It is chordless, is not a triangle, and cannot have length at least seven (the vertices in positions 0,1,3,4 give an induced 2K2). It is therefore C5. A vertex outside it cannot have exactly one neighbor on it, as that edge together with the cycle edge opposite the neighbor would form 2K2. Triangle-freeness caps the number at two, and the neighbors cannot be adjacent. A vertex with no cycle neighbors must be isolated: if it had a neighbor with two cycle neighbors, choose a cycle edge avoiding those two, and if its neighbor also saw none, choose any cycle edge.

Every nonisolated vertex is now classified by the pair of cycle neighbors of exactly one C5 vertex. Vertices in equal or nonadjacent classes share a neighbor and cannot be adjacent. Vertices in adjacent classes must be adjacent: choose the two exclusive cycle neighbors, which are nonadjacent; a missing cross-edge would give an induced 2K2. Thus the graph is a C5 blow-up with isolated vertices. Its class sizes s_i satisfy s_(i−1)+s_(i+1)=q for all i. This gives s_(i+4)=s_i, so all five sizes equal q/2. The isolated group including z has size q/2 as well. At the quotient order six, the anchor link is a pentagon, giving precisely the ten projective faces of the [five-flag/Petersen model](https://github.com/eliottcassidy2000/math/blob/2d2c0328aea3296219d570e61c5908fab106ff1d/research/projective-plane-tournament-triangle-one-error-bank.md). A pair across distinct quotient groups lies in two quotient faces, so its active degree after blow-up is q.

## Census at the boundary

Pairs of active degree zero are precisely the pairs within a group, so the partitions can be recovered from the support. The number of labeled invisible nonzero difference possibilities (as the omitted addresses vary) is
```
(3q)! / (6(q!)^3)
    + [q even] · (3q)! / (60((q/2)!)^6).
```
For the second term, on a fixed six-group partition one named quotient group has 12 possible pentagon links, each determining the whole pattern. At n=6,q=2 the two terms give 15 tripartite supports and 12 projective supports. The former are exactly the rainbow octahedra attached to the perfect matchings, related to but distinct from the two individual sides of a [Pasch incidence trade](https://github.com/eliottcassidy2000/math/blob/009f42ee057f73b4910a319b3d7967f6cad62a00/research/hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md). At n=9,q=3, there are only the 280 tripartite supports. Neither statement claims a positive distance bound once one crosses the sharp injectivity threshold or an arithmetic descent result.
