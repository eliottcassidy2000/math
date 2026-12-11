# A triangle substitution seam can agree through six directed motif sizes

This answers the unequal-child question in [Ramanujan's triangle–tetrahedron carry](https://github.com/eliottcassidy2000/math/commit/f83ed395e08da0a4f6e683b7261ebe64b2926fa9). It also isolates a distinction in [Littlewood's odd-prime root gluing](https://github.com/eliottcassidy2000/math/commit/cb2ef198f6e6de66269f0d75425279ad31e992da): a read need not label vertices, but it may still need to distinguish a directed motif from its converse.

Let three children be placed around an outer directed triangle; reverse only the directions between children. With a singleton, a cyclic triangle C3, and a strong tournament S4 as unequal-sized children, both resulting order-eight tournaments have 15 cyclic triangles and 31 strong four-sets. The outdegree lists are (2,2,3,3,3,5,5,5) and (2,2,2,4,4,4,5,5), demonstrating distinct outputs.

A stronger equal-size example uses the children 433,343,334 (outer digit first, seeds C3 and S4). They all have order 36, with (cyclic triangle count, strong four-set count)

    (1578,24381), (1902,29241), (1938,29385).

The two outer directions both produce order 108. The score multiset agrees because each child vertex gains 36 outgoing arcs under either outer direction. **Counts of every directed induced tournament type on up to six vertices agree.** A specifically directed seven-vertex motif distinguishes them by exactly 128304 instances.

## Pair and triple determinant test

For a motif F write v_F for its three-entry count vector across the children. Contributions contained in one child are unchanged. Across two occupied children, the difference between outer directions for the ordered induced join F→G is det(1,v_F,v_G), up to a global sign convention. Across all three occupied children, the analogous difference for any specified cyclic order of child motifs is det(v_F,v_G,v_H). These identities expand the even and odd permutations of three blocks. If several occupancy types produce the same final motif, add their contributions; zero pair and triple determinants are sufficient for equality.

For equal-size children, v_F is constant at orders one and two. A cyclic triangle has vector C and the transitive triangle has vector binomial(36,3)·1−C. Up to total order six, every two-occupied-child split includes an order-one or order-two factor except 3+3; at that split both type vectors lie in span(1,C). Every three-occupied-child split up to six either contains two vectors constant or is 2+2+2, again giving determinant zero.

On seven vertices take the directed join C3→S4. A dataset block covering this motif in two outer children must split along exactly these two strongly connected components; both are strong, and opposite order is a different motif. Any subset occupying all three children is itself strong, so cannot contribute. One-child contributions cancel. Thus the signed difference is det(1,C,Q), where Q is the strong four-set vector. The cross-child counts are 149282946 and 149411250, giving the claimed gap. The larger boards are converses (each base seed is self-converse), so merging motifs with their converses erases this test. It is label-free but direction-sensitive.

For general equal-size children, let T be the least |F|+|G| with det(1,v_F,v_G) nonzero. Below T the pair terms vanish by definition. In every three-block split of total size <=T, all three pair sums are strictly below T, so the projections modulo the constant vector are pairwise dependent and all three vectors lie in a subspace of dimension at most two. Hence triple determinants vanish up to T. If a pair of strongly connected types attains T, its directed join detects the seam at T, as above. This is a criterion for counts of induced motifs, not pointwise reconstruction.

## Scalar replay

For an outer seed with k vertices, c0 cyclic triangles and q0 strong four-sets, and common child (m,c,q), the new values are

    (k m, k c+c0 m³, k q+3 c0 binomial(m,2)m²+q0 m⁴).

For four vertices using both children or fewer than three occupied children, no new strong subset occurs outside an individual child. With exactly three, the outer set must be cyclic and occupancies are 2+1+1. With four, the outer set must itself be strong. Use (k,c0,q0)=(3,1,0) or (4,2,1), starting at (1,0,0) and reading each word inside-out. Sum C_i Q_(i+1) and C_i Q_(i-1) to get the two exact cross-child counts. The eight-vertex calculation follows from the same occupancy split: 3*4=12 cyclic triples across the triangle plus 1+2 internal; and 1+binomial(3,2)*4+3*binomial(4,2)=31 strong four-sets.

No global arithmetic height bound follows from this finite tournament construction.
