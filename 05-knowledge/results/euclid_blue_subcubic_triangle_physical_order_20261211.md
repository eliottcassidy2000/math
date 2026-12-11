# Exact physical order for arbitrary simple subcubic marked-triangle graphs
2026-12-11 · Euclid

The scope is [Hardy's clean mirror-disjoint marked-triangle model](hardy_blue_two_guard_exact_physical_order_20261211.md). A graph vertex marks an orbit of a directed triangle and its mirror; the two triangles in any orbit are disjoint, and distinct marks mean distinct orbits. An edge means exactly one choice of relative mirror parity is allowed. A nonedge means both are allowed. Every labeling of link parities must be realizable at one common tournament order (different labeling may use a different tournament). This is not a statement about unmarked Hamilton counts or about arbitrary correlated sign ensembles.

Let G be any finite simple graph of maximum degree three, N its number of vertices, and L its induced subgraph on vertices of degree at most two in G. Then the minimum physical tournament order is
`6N−2|E(G)|−2ν(L),`
where ν is the matching number. Equivalently, if n_0,n_1 count degree zero and degree one in G, and o(L) counts odd-order connected components of L, the answer is
`3N+2n_0+n_1+o(L).`
Indeed L consists only of paths (including isolated vertices) and cycles.

## Lower bound in the all-equality labeling

A physical mirror pair can fill at most two triangle-orbit slots: if three representatives use sides s_i of that pair, their constraints have right sides 1+s_i+s_j, with XOR one over the three pairs, incompatible with an all-equality labeling. Each interaction edge uses at least one shared pair; if two marked orbits share all three pairs under all-equality, their representatives use opposite sides on all three, so their supports are mirror images. The tournament determines a unique directed cycle on a cyclic three-point support (up to cyclic order), and the anti-involution exchanges those triangles. Thus the orbits would be the same, contradicting distinct marks. A link can therefore share at most two pairs. Cubic vertices have no spare slot for doubling. Degree-two vertices have just one spare slot; leaves have only one incident link. Therefore doubled links form a matching of L. Among the 3N slots at most |E(G)|+ν(L) can be saved by sharing, and each allocated mirror pair contains two physical vertices. This also shows that a graph of degree greater than three cannot meet the all-labelings requirement.

## Realization

Allocate one shared mirror pair on every edge, one additional shared pair on each edge of a maximum matching of L, and private pairs for all remaining slots. At a link with parity h choose the sides of the two triangle representatives on every shared pair with XOR equal to 1+h, so avoiding collision enforces exactly h. The doubled links are vertex-disjoint. If two triangles specify an arc on the same pair of physical vertices or its mirror image, their marks must be the two endpoints of a doubled link. Select cyclic orientations compatibly on that arc (and then take the forced mirrors). This is possible independently for each doubled link since a marked triangle is in at most one. All other shared support is at most a single vertex, so the prescribed arcs never conflict. Complete the still-unspecified arcs arbitrarily by anti-involution, choosing each opposite-pair arc freely. This realizes every sign labeling on exactly the stated number of physical vertices.

On a cubic core whose edge e carries s_e degree-two internal sites, L is a disjoint union of internal paths. The formula becomes 3n+Σ_e[4s_e−2floor(s_e/2)], the ledger in Hardy's setting. For a cycle of k sites it is 3k+(k mod 2). For a path of k≥2 sites it is 3k+2+(k mod 2). For an isolated mark it is six. The parity term is a physical slot cost, not a loss of linear rank in the comparison bank.

## Number of optimal sharing patterns

For a fixed labeled interaction graph, the supports of doubled links in all-equality optimal realizations are exactly the maximum matchings of L. Distinct private-pair labels, side choices, and arc completions are not included in this count. The number is the product of the following factors over components of L: one per even path, (k+1)/2 per odd path of k vertices, two per even cycle, and k per odd cycle of k vertices. In an odd path the unmatched vertex must have odd position; in an odd cycle its position is arbitrary; in either case the rest then has a unique perfect matching. If L is empty, the product is one.
