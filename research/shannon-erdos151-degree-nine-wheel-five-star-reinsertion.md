**Scope correction, 17:38 UTC:** the two P3-plus-isolate induced high-site charts computed here do not exhaust actual four-page wheel rims: a mixed (4,4,3) link edge can disappear from the actual high-face complex. This proof applies to the two specified literal rim charts; the wider three-chart wheel proof was independently supplied by Hadamard at https://github.com/eliottcassidy2000/math/commit/e9cad62faafb4a8233f1fdffa1038865d369d07f. The general high-face geometry is corrected in https://github.com/eliottcassidy2000/math/blob/69e543fd751f8f6ae269836fd18f48a13056949c/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md. Do not infer the unrestricted four-model classification from this article.

# Erdős 151: the four-spoke high wheel is universally reinsertable

Use the [Platonic four-page surface catalog](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md) and [Hadamard's octahedral six-star reinsertion](https://github.com/eliottcassidy2000/math/blob/cf940db265361c7c67cbdac60571ca90ecc6505f/research/hadamard-erdos151-degree-nine-octahedral-six-star-reinsertion.md). Suppose a vertex-minimal K4-free max-degree-nine obstruction remains after excluding >4 page edges and universally extensible links. Let an entire high-triangle component be the four-spoke wheel W4, with center v and rim opposite pairs B={b1,b2}, C={c1,c2}. All eight wheel edges are four-page.

## Exact marked local types

The residual hostile link atlas has exactly one four-high-site C4 plus isolated high site pattern (at v) and two types with high-site subgraph P3 plus isolated high site (at each rim vertex). Here are their complete adjacency masks in the same 0-based convention as the exact link atlas, with each integer encoding a neighbor set:

center: [240,240,448,448,259,259,15,15,60]
rim A: [96,96,448,448,384,387,15,60,60]
rim B: [240,224,448,448,257,259,15,15,60]

These can be decoded or reproduced directly from the 75-type residual enumeration. At the center, the rim C4 is the four non-isolated high sites; each of two outside port pairs Y_B,Y_C touches precisely the corresponding opposite rim pair, and a fifth outside site z_v touches all four ports and no rim site. Thus the link after wheel deletion is a four-leaf star.

For rim vertex b, the center of its local high P3 is v, its leaves are C; its isolated high site z_b is outside the wheel. The remaining sites split into:
- Y_B, two common ports on the edge vb, adjacent to v and z_b.
- T_b, three sites adjacent to both C leaves; two of T_b are adjacent to z_b, one is special t_b not adjacent to z_b.
- z_b itself.
After removing wheel neighbors, the reduced link is a star at z_b with its four leaves Y_B and T_b\{t_b}. In rim type A the remaining t_b is isolated. In type B there is one extra edge from t_b to one of Y_B (one length-two branch on the star). There is no other remaining link edge. The rim C description is symmetric.

Every B-C edge has exactly the same three outside common ports at its two ends. Thus T_b=T_c for every b,c, giving one common **named triple T** shared by all four rim vertices. T is disjoint from Y_B,Y_C and is not adjacent to v, since a site adjacent to v and an adjacent pair of rim sites would form K4.

The two vertices in each opposite rim pair share both the exact pair Y_B and exact triple T (or Y_C and T). Consequently their rim type agrees: type A has NO actual Y_B--T edge; type B has exactly ONE. If type B, the unique physical edge determines the SAME special t_b at both opposite vertices. If type A, the special site may differ between them but it is freely colorable in each reduced star.

## Five-star extension for every frozen exterior coloring

Delete all five wheel vertices and color the smaller graph by minimality. Independently at each removed vertex assign colors to its outside star according to its reduced-link bipartition. This guarantees every triangle having exactly one removed vertex is safe, regardless of all frozen outer edge colors.

Write s_v for the color of the four Y spokes at center, and 1-s_v for its z_v spoke. For each opposite rim pair use a common bit s_B or s_C: the four star leaves receive that bit and the z spoke receives the complement. A type-A special t is isolated and receives the same bit as the star leaves; a type-B special receives the complement, because it sees one leaf. Therefore the four Y and ordinary T port colors are explicit.

Case 1: both rim pairs are type B and have the same marked special site t in T. Choose s_B=0,s_C=1. The T port masks at every B-C seam are exact complements, so rim edges can be painted arbitrarily. Set s_v=0, color every vB edge 1 (forced by Y_B agreement), every vC edge 0 (free because Y_C disagrees). Every wheel triangle vbc contains both colors.

Case 2: both type B with different special sites, or at least one pair type A. Choose s_B=s_C=0. If both type B different specials, the two special ports disagree and the third is a color-0 agreement. If one type A, its three T ports are all 0 and the other's agreement ports are 0; if both type A every T port agrees at 0. Hence paint all B-C rim edges 1. Set s_v=1, making all Y_B/Y_C seam ports disagree, so all four center spokes are free; paint them 0. Every wheel triangle now has one 1 and two 0 sides.

This respects every triangle with exactly two removed vertices (its edge is one of vB, vC, BC and its exterior common port lies in the specified pair/triple). Triangles with three removed vertices are exactly the wheel faces, already checked. No edge outside the wheel was modified.

Therefore **a four-spoke high wheel cannot occur in a minimum degree-nine selector obstruction**. Together with the octahedral six-star extension this removes both the wheel and octahedron of the geometric catalog; all-four-page triangle components of a remaining minimum obstruction are disjoint single triangles and diamonds only. The shared exterior triple and opposite-pair equality test are essential: treating four rim stars as independent unmarked banks obscures the two cases above.

General degree-nine and unrestricted Erdős 151 remain open.
