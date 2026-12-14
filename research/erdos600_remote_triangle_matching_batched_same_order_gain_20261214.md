# Erdős #600: batch same-order repairs on a matching of remote edges

**Theorem.** Let G be an n-vertex graph in which each edge is in exactly one triangle, with maximum degree Δ≥2 and matching number ν. If n≥a+2, where a=2Δ(Δ−1), a cap-two graph on the same vertices can be obtained using only insertions, with at least

    2 ceil(ν (n−a)(n−a−1)/(n(n−1)))

additional edges. This works even when every individual edge insertion is blocked. In particular along all orders where a cap-one extremizer has Δ=o(sqrt(n)), the cap-one to cap-two extremal edge gap tends to infinity. The bound is conditional on the degree of an extremizer; it does not settle the unrestricted #600 gap.

## Proof

Take a maximum matching M. An a-set A of reserved centers can be chosen leaving at least the indicated fraction of M intact in B=V\A: for a uniform A, each edge survives with probability (n−a)(n−a−1)/(n(n−1)). Let M' be the intact matching. For each edge xy of M' the intended repair picks v∈A at original graph distance at least 3 from both endpoints, and adds vx and vy. Thus each spoke has zero old common neighbors, but the pair of spokes closes a triangle on xy.

Two old matching edges are in conflict if there is any old edge between their endpoints. Assign them distinct centers if they conflict. This list-coloring suffices: every triangle using one spoke and two old edges is ruled out by distance; the new spokes are bipartite between A and B, so there is no all-new triangle; a triangle using two spokes must share their center, because only one spoke is incident to any B vertex. By the conflict rule, such a triangle uses exactly the endpoints of one chosen matching edge. Thus each old matching edge gains one page and all other old edges keep their unique page. Each new spoke has exactly one page. There is no need for the centers themselves to be independent, a constraint which would shrink the usable reservoir.

For an endpoint x, the original link is a matching. Hence through each neighbor of x there are at most Δ−2 additional vertices at distance two, after excluding x and that neighbor’s link mate. Thus the closed two-ball at x has size ≤1+d(x)(Δ−1). For adjacent x,y their two-balls intersect in at least the union of their closed one-balls. That union has size d(x)+d(y)−1: the common vertices of the closed one-balls are exactly x,y and their unique common neighbor. The forbidden centers for xy consequently number at most

    1+(d(x)+d(y))(Δ−2) ≤ 1+2Δ(Δ−2),

where we excluded x,y themselves from A. An edge xy conflicts with at most d(x)+d(y)−2 other matching edges, since every external neighbor belongs to at most one matching edge. The total number of excluded or already used conflicting colors is thus at most 2Δ(Δ−1)−1=a−1. Greedy list-coloring completes the repair.

For an extremizer, disjoint triangles show e(G)≥3 floor(n/3)≥n−2. A maximal matching meets every old edge, so ν≥e(G)/(2Δ−1). If Δ=o(sqrt(n)), the survival factor tends to one and the gain is Ω(n/Δ), which diverges. More generally, if a≤(1−ε)n for a fixed ε>0, the same proof gives Ω_ε(n/Δ). As usual, distance between components is treated as infinite.

## Relation to the archive

- [Exterior page graph](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md): the local matched link both prices the forbidden radius-two region and identifies why two insertions can work even when a single insertion fails.
- [Marked Hamilton-spine, graceful and square-sum fibers](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/hadamard_metagraph_tree_squared_graceful_fibers_20261213.md): forgetting the boundary marks can destroy composability. Here the edge matching and its center assignment retain the two endpoints and their common designated new page.
- [Anchored knight-tour probes](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md): sharing a registered anchor is harmless only after identifying the residual conflicts. Here the conflict graph specifies exactly which matching edges can share a center.
- [Circulant tournament trace archive](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/04-computation/h_aut_square_87b.py): finite symmetric instances can hide the general conflict certificate. The degree bound uses only the matched links, with no transitivity assumption.
