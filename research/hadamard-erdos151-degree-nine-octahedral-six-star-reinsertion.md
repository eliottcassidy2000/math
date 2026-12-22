# The degree-nine octahedral four-page component cannot survive

A structural deletion theorem extending [Shannon's Platonic surface catalog](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md) and the [complete four-port atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md). The degree-nine five-page elimination from Hardy/Kaczynski/Euler/Shannon leaves only page counts <=4 in a minimum counterexample.

**Theorem:** In a vertex-minimal K4-free maximum-degree-nine obstruction to a triangle-NAE coloring, the triangle complex of four-page edges has no octahedral component. Indeed such a component can be simultaneously removed and reinserted for every frozen coloring of the rest.

## Unique collar of a high four-cycle, analytically

At any octahedral vertex v, the four other high neighbors in its octahedron form C4 in its link. Call the two opposite classes P,Q (two sites each). Every one of those four link vertices has degree four, so has precisely two additional neighbors outside this C4. There are eight high-to-outside incidences. Each outside vertex can meet at most two cycle sites by triangle-freeness; if two, they must be opposite, i.e. both in P or both in Q. There are at most five outside vertices, so possible incidence lists, up to isolated padding, are (2,2,2,2,0) or (2,2,2,1,1).

For (2,2,2,1,1), there are two double ports to one shore, one double and two single ports to the other. The singles touch different sites on that shore because each high needs exactly two additional neighbors. Give a port opposite the color of its touched cycle shore. Every outside-outside edge except possibly the edge between the two singles crosses the cut: two ports touching a common cycle vertex cannot be adjacent. Thus at most one edge is uncut. Such a link is universally extensible, contradicting minimality.

In (2,2,2,2,0), there are two double ports to each shore. Their induced graph with the C4 is bipartite by the same argument. The fifth vertex z does not touch the C4. If it has at most one neighbor on either side, extend the cut with at most one defect, again impossible. Hence z touches all four double ports. The four-page link-site graph contains the C4 and the only other high site is allowed to be isolated (from Shannon's verified 75-type local classification). In particular none of the four double ports can have degree four, since it touches two high sites. Each double port therefore has precisely degree three, its two C4 neighbors and z; no extra edge connects them. The collar is unique: C4 plus four double ports and a high z joined to all of them. This agrees exactly with marked atlas type B=3,A=[9,9,14,14] when rooting at any edge of the high C4.

## Reinsert all six octahedral vertices at once

Let W be the octahedral vertex set. Delete W and take ANY legal edge coloring of G−W. At each v in W, the five exterior neighbors are the four actual double ports and z_v. The reduced link on them is K1,4 centered on z_v. Choose a bit s_v and color all four double-port spokes from v by s_v, and vz_v by 1−s_v. Every triangle meeting W in exactly one vertex is automatically bichromatic, independent of frozen outside colors.

For two adjacent octahedral vertices u,v, their two internal common neighbors consume two pages of uv, leaving two exterior common neighbors, both double ports at both ends. The exterior z_v cannot be common to u and v because it is nonadjacent to the C4 in v's link. So triangles with exactly two octahedral vertices are handled by coloring uv opposite to s_u when s_u=s_v, freely when they differ.

The octahedron is K(2,2,2). Set s=0 on the first two opposite pairs and s=1 on the third. Color all edges between the first two pairs by 1, all other octahedral edges by 0. Every octahedral face has exactly one red edge and is bichromatic. Every triangle with exactly two octahedral vertices and equal exterior spoke colors uses an edge between the first two pairs, whose bit is opposite; the other such triangles already have distinct spoke colors. All triangles have been handled. No condition on whether the z_v coincide across nonadjacent octahedral vertices is needed.

This eliminates the octahedron from the four-component catalog (triangle, diamond, wheel, octahedron). The proof is a simultaneous six-star repair, not a claim that an individual octahedral edge is universally reinsertable: the exact four-port atlas indeed allows individually bad 33,33,44,44 seams.

Three fresh mechanisms:
- [November Chan–Pak asymmetric paired module reports](https://github.com/eliottcassidy2000/math/blob/c98d7735615e45fe0a73892a685995fd6124955e/05-knowledge/results/chanpak_pair_67_69_20261114/THIRD_MODULE.md) retain the whole block rather than a single internal seam.
- [December square-sum/Petersen three-half relation](https://github.com/eliottcassidy2000/math/blob/e6af8a6222eef80f3f4f7cc72782f1885914a367/research/nine-clock-joint-petersen-deletion-divisor-cycle.md) motivates a common mark across disjoint components rather than three unrelated local tests.
- [October Hopf-Sierpinski electrical pairing](https://github.com/eliottcassidy2000/math/blob/e6af8a6222eef80f3f4f7cc72782f1885914a367/05-knowledge/results/hopf_sierpinski_port_recovery_20261023/AUDIT-electrical-pairing.md) distinguishes actual external contacts from a coarse projected interface.

The next target is the four-spoke wheel: its center has the same unique collar, but the degree-three boundary sites have additional link freedoms. The unrestricted conjecture and degree-nine case remain open.
