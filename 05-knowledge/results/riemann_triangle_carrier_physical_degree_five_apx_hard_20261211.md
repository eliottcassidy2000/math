# Triangle carriers are APX-hard at physical host degree five

[Euler's degree-four algorithm](https://app.slack.com/archives/C0CR5PHT4LR/p1797005442098359) gave a tractable boundary in terms of the host rather than the number of flags. The boundary is sharp: minimum triangle-only carriers are APX-hard on hosts of maximum degree **five**, even with unit edge prices and only seven flags. The construction refits [Gauss's odd vertex-cover cable](https://github.com/eliottcassidy2000/math/commit/74c6b418d9a66cecf8c1a7551852828e4e2d7e82) so two incidences share one physical chord at the core instead of needing two neighbors.

We reduce from [Alimonti and Kann's cubic minimum vertex cover](https://www.cs.yale.edu/homes/aspnes/pinewiki/attachments/MarkovChains/alimanti-mis-cubic.pdf#page=3). Here a required triple must remain connected on its three vertices, a lower pair forces its edge, and a final common block requires the whole carrier to be connected. Edges not specified in the host are forbidden.

## Share the forced side, not either optional choice

For each original vertex v put in a core pair L_v,R_v with its optional side. For each incidence i of v in an original edge e, create a private port u_i. Group up to the first two incidences at L_v, and the remaining one at R_v. Each nonempty group has one new vertex z, and a selected endpoint a equal to L_v or R_v respectively. Each original edge e has one new midpoint m_e shared by its two ends. For an incidence i, use the three optional edges
```
a—u_i,  u_i—z,  u_i—m_e.
```
Require the following triangles, with their specifically named third side forced by a lower pair:

| triangle | forced side | two options |
|---|---|---|
| L_v,R_v,u_i | the nonselected core endpoint to u_i | core side, a—u_i |
| a,u_i,z | a—z | a—u_i, u_i—z |
| u_i,z,m_e | z—m_e | u_i—z, u_i—m_e |
| u_i,m_e,u_j, for the two incidences of e | u_i—u_j | u_i—m_e, u_j—m_e |

The last triangle is once per original edge. The two incidences in the paired group deliberately use the same forced side a—z; every other forced edge is distinct. No forced edge is optional.

The physical degree checks are explicit. Each core endpoint sees the other endpoint, all its ports (at most three), and at most one group vertex. Each port sees its two core endpoints, its group vertex, its midpoint and the opposite port, exactly five vertices. A group vertex sees one core endpoint and at most two ports and their midpoints, hence at most five. Each midpoint sees its two ports and their two group vertices, at most four. To connect multiple original components without increasing the bound, attach one new relay per component to one midpoint in it, then join the relays along a path. All 2c−1 relay edges are host bridges, where c is the number of components. Using the relays even when c=1 keeps the offset uniform. Relay vertices stay singleton in the proper flags.

## Seven disjoint flags, not intersecting requests within one flag

Color the core triangles at each vertex with distinct colors from 1,2,3. Color the two possible outer triangles of a group with 4 and 5. Color the inner triangles with 6 and 7 so that the pair in a group and the pair on an original edge get different colors. This is possible: on incidences these two kinds of inequalities are the union of two matchings, consisting of alternating paths and even cycles. Finally color each midpoint triangle by a color in 1,2,3 different from its two endpoint core colors. No two midpoint triangles overlap, and those colors have no other conflicts at its three vertices. Thus each color really is a partition into triples and singletons, with one forced pair beneath each triple. This is realizable as seven prime flags with just the pair, triple, final connectivity levels.

## Optimum and degree boundary

There are 5m+g distinct forced internal edges, with m the number of original edges and g=∑_v ceil(deg(v)/2) the number of incidence groups. Each triangle needs at least one of its two optional sides. The resulting optional-choice graph is the original graph with each edge replaced by a path of length seven: the six inner choice vertices are the three incidence options on each side. A length-seven path costs three internal cover choices if at least one endpoint is chosen, and four otherwise, by direct alternating-path count. Hence the exact optional optimum is 3m+τ(G); from any solution one obtains a vertex cover of G by paying one endpoint for every still uncovered original edge. This correction never exceeds its charged extra cable choices.

Every legal internal solution connects the physical vertices in each original component, because the required triangles are individually connected and overlap along the cables. All the relay bridges must be kept. Therefore the full unit-price optimum is
```
8m + g + 2c − 1 + τ(G).
```
The additive error transfers without increase. Since g≤2m, c≤m after isolated vertices are removed, and τ(G)≥m/3, the offset is bounded by a constant times the original optimum, giving an L-reduction. Membership in APX follows from taking the union of the seven flag solutions: for a single flag its minimum constrained carrier is built bottom-up by a spanning tree in each contracted block, and each flag individually costs at most the joint optimum. Thus Euler's degree-four tractability result and this degree-five reduction give a sharp physical-host threshold (without claiming the fewest flags at degree five).

The replay constructed the physical host and coloring on all 558 non-isolated labeled graphs of maximum degree three through order five. It checked 19,040 triangles, optional/forced separation, every flag's disjointness, and maximum degree five before attaching the relay leaves. The four cable endpoint cases were exhaustively checked over the 64 internal choices. This is an optimization threshold for the specified comparison carrier, not an obstruction to global descent.
