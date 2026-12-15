# The Petersen triangle-face incidence transfers the full 2-primary critical-group part

Use the [six chosen pentagons](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md). Write B for their six-by-ten membership matrix, with columns labeled by vertices of the Petersen graph P. The related [three-row seam lattice](https://github.com/eliottcassidy2000/math/blob/87e6d96b10ce56dc5f66a103e0948606b2dd8ff8/research/weil-petersen-45-three-row-torsion-and-signed-rails.md) uses all fifteen pairs of the six pentagon labels. There is a direct geometric map between these coordinates.

For each Petersen edge, the two corresponding triangle faces share an edge. Subtract their indicators; this gives the oriented incidence vector of the two **opposite vertices** of the triangles on the common edge. In the explicit ten-column order
`356,245,126,134,146,234,125,135,236,456`,
the opposite-vertex pairs over the 15 Petersen edges are all fifteen edges of K6 exactly once. Direct replay: take pairs of listed triples with symmetric difference of size two; writing the differences as binary masks gives
`33,18,12,20,9,34,10,48,5,36,3,24,17,40,6`
in nested lexicographic column-index order. Consequently, if D_P is the vertex-edge incidence of Petersen, then B D_P is the vertex-edge incidence of K6 after permuting and reorienting edges; in particular B L_P B^T=L_6, where L_P and L_6 are the Laplacians. Although B has full integer image of index 3, it pushes Petersen edge changes onto the entire saturated total-zero lattice of K6. The index 3 is in the **total** direction, not a defect on these unbudgeted transfers. This distinguishes it from the three-row fixed-budget triangle defect.

## A pair of integral maps on critical groups

Each indicator row of B is a pentagon whose complement is a pentagon, and each vertex has exactly one crossing neighbor. Thus B L_P=2B-J_{6 by 10}. Also each column sum of B is three and each row sum is five, giving
`3 B L_P = L_6 B,      B^T L_6 = 3 L_P B^T.`
Write K(G)=total-zero integer vertex lattice modulo the image of its Laplacian. Both B^T:K(K6)->K(P) and 3B:K(P)->K(K6) are therefore well-defined, with composite 3BB^T=9 times identity on the total-zero representatives. Since K(K6)=(Z/6)^4, this composite is identity on its 2-primary part. The Petersen critical group has order 2000 from its nonzero Laplacian eigenvalues 2 (multiplicity five) and 5 (multiplicity four), so its 2-primary part has order 16. The two maps identify that full part with the 2-primary part of K(K6), and annihilate the nonshared odd-primary parts. This supplies an exact torsion dictionary independent of the width-45 CRT register.

This does not assert that graph critical groups are elliptic torsion or that an Ogg prime list controls the graph. The bridge is the indicated integral incidence transport.
