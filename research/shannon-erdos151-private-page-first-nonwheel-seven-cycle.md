# Erdős #151 private-page interaction: the first non-wheel cycle has length seven

This refines the [private-edge min-cut decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797967405352789) and [roof-dual extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797967452691819). Let G be any simple K4-free graph in which each triangle under consideration has a private edge, meaning it belongs to exactly that triangle in G. Choose one private edge for each such triangle and eliminate it. Let B be the interaction graph on retained physical edges, putting a pair edge between the other two edges of each triangle. Distinct triangles cannot give the same pair. Triangles with two or three private edges contribute only pendant edges to B's cyclic core.

**Theorem.** B is triangle-free. Every simple cycle in B of length four, five or six is centered at a single physical vertex of G: the retained variables are its distinct spokes, and the eliminated edges are a rim cycle of private pages. The bound is sharp: the square of C7 supplies an induced seven-cycle in B with no common physical center, with degree four and every edge on at most two triangles. Thus the first genuinely nonlocal odd-cycle obstruction to the min-cut gauge is at length seven; every five-cycle obstruction is a literal centered wheel.

## Proof by rotating centers

Write a simple cycle of B as e_0,...,e_{l−1}, with distinct retained physical edges. For each i let v_i be the common endpoint of e_i and e_{i+1} (indices cyclic). The edge in B represents the triangle obtained by adding the chord between their other endpoints, which is its selected private edge.

If every v_i is the same v, all e_i are spokes at v. Their other endpoints are distinct; the selected private edges form their literal rim cycle. In length three the spokes and rim form a K4, excluded.

Otherwise contract maximal cyclic runs of identical v_i, recording their lengths r_i≥1. Whenever v_{i−1}≠v_i, the retained edge e_i joins those two distinct centers. The resulting s transition edges form a closed trail with no repeated edges. Hence s≥3 in the simple graph G. When s≤5 this trail is a simple cycle: a repeated vertex would split it into two edge-disjoint closed trails, each of length at least three. For s=6 it is either a simple hexagon or two triangles sharing a vertex.

A center run of length one is a direct corner: its previous and next transition edges themselves form one B pair, so the chord between the previous and next centers must be private. A retained transition edge is **never** such a private chord, as it appears in two different triangles of the B cycle.

* s=3: no direct corner is possible, because its chord would be a retained side of the physical triangle. A length-two run is also impossible: the single intermediate spoke vx must make a triangle with each transition edge at v. Then x is adjacent to both other vertices of the physical triangle, producing K4. (The intermediate spoke differs from both transition edges, so x is distinct.) Therefore all three runs have length at least three, and l≥9.
* s=4: two direct corners at opposite vertices would demand the same diagonal as private to two triangles. Two direct corners at adjacent vertices create both diagonals and hence K4. Thus at most one direct corner, and l≥1+2+2+2=7.
* s=5: four or five direct corners add at least four of the five diagonals, giving K5 minus at most one edge. This contains K4. At most three corners can be direct, and l≥3+2+2=7.
* s=6 and l≤6: every run is direct. If the closed trail is two triangles sharing a vertex, one of the two nonshared centers of either triangle requires the third side as private, contradicting retention. If it is a simple hexagon, every distance-two chord is present. A chord between vertices 0 and 2 then has common neighbors 1 and 4, so it occurs in two triangles and cannot be private. Both cases are impossible.
* s≥7 requires l≥s≥7.

This establishes the classification.

## Sharp witness

In G=C7², join vertices whose circular distance is one or two. The graph has degree four. Each triangle consists of three consecutive vertices: for example the edge {0,2} has just the common neighbor 1, and every triangle contains one distance-two edge. This also shows there is no K4. Eliminate the seven distance-two edges, one for each triangle; they are private. The seven distance-one edges remain, and successive edges interact, giving exactly B=C7. They have no common endpoint. The distance-one edges lie on two triangles, and the distance-two edges on one, within the actual #151 physical page and degree caps.

## Consequences for the repair program

One can remove all star-centered five-cycles by branching on named spokes of the appropriate physical centers. Every remaining odd cycle has length at least seven (unless the graph was already gaugeable). More concretely the bad five-cycles can be identified **locally in physical vertex links**, without enumerating arbitrary cycles of the auxiliary interaction graph. Do not conclude the remaining core is bipartite: C7² is an explicit counterexample. It is possible to use the roof-dual bound on that residual core instead of merging an entire collar into one coarse block. The theorem classifies interaction cycles and supplies an exact physical obstruction; it does not resolve #151 or assert all degree-nine collars have private pages.

## Cross-session paths

* [Square-sum Hensel matchings](https://github.com/eliottcassidy2000/math/commit/87af38f73e427a6d8a5e22ba3bd4386330e681d4) distinguish a genuine named physical matching from an entire visible palette fiber; here the actual shared endpoint, not the anonymous pair-cost, identifies the wheel.
* [Projective determinant collars](https://github.com/eliottcassidy2000/math/commit/fcb2395559fbe694e7295a2700a6f76f188f401f) keep the tetrahedral four-face relation intact under chart changes. Here the four-vertex completion is forbidden by K4-freeness, killing two neighboring direct corners and the two-step triangle run.
* [Brouwer–Haemers tensor page budgeting](https://github.com/eliottcassidy2000/math/blob/f8c09505914f4c7a3e55dd514d3fcb5abea21086/research/erdos600_brouwer_haemers_tensor_deletion_barrier_20261214.md) distinguishes actual page incidence from adjacency alone. Opposite direct corners of a square demand the same private diagonal twice, and the squared hexagon gives a second triangle on every required chord. Both fail by the literal page budget, not just topology.
