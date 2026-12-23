# Exact three-color coupling tariff and an irreducible tetrahedral compatibility obstruction

Ordered cycle 34/223, source 000216 README at a9d52cd52f439085d5bcb306a8c318cd258878e9. The common-uniform threshold argument on two colors inspired this independent finite probability geometry. No claim about circuit lower bounds or the cubic bisection constant.

Let p_1,p_2,p_3 be arbitrary distributions on a finite color alphabet. For each color a, sort the three masses as l_a<=m_a<=h_a. Write L=sum_a l_a, M=sum_a m_a. The exact minimum expected disagreements across the three pairs, over all joint couplings, is

3 − 2L − min(M,1).

The sum of three separate pairwise total-variation minima is 3−2L−M. Thus the exact extra cost of simultaneously coupling all three is max(0,M−1). In particular, pairwise-maximal couplings coexist iff M<=1. For two colors M=1 always (the medians of complementary probabilities are complementary), which explains the special strength of the common-threshold construction.

Proof of upper agreement bound. Pairwise agreement for any one color cannot exceed the smaller marginal. Summing all three pairwise upper bounds gives total agreements <=2L+M. Also at any outcome total agreements equals 3 if all agree, 1 if exactly two agree, 0 otherwise. The all-agree probability is <=L, so total agreements <=1+2L.

Construction: reserve disjoint intervals of length l_a for the event all three have color a. In the remaining time of length 1−L, each color has at least one zero marginal. Its available pair agreement length is exactly m_a−l_a, and that pair uses the two largest positive residual masses. If M<=1, reserve all these pair intervals, all disjoint. Leftover color masses can only be singleton contributions at the unique largest marginal index for that color. Fill all unoccupied portions for each vertex independently from its remaining marginals. No collision can occur between two such singleton contributions of the same color (the index is unique), or with a pair interval of that color (which necessarily occupies that unique index). Hence all pairwise minima are attained. If M>1, reserve any sub-length of each pair interval within its capacity so the total allocated pair length is exactly 1−L. This covers the remaining sample space; at each such interval the third vertex cannot have that pair color because its residual marginal for the color is zero. Assign its leftover masses on its vacant intervals, possible since total lengths match. Thus the second upper bound is achieved.

The extra cost is at most 1/2 since 2M<=sum_a(m_a+h_a)=3−L<=3. Equality iff each color has one zero mass and its other two masses equal (allow all zero). Example: the three uniform distributions on the three distinct two-color subsets have M=3/2 and L=0, requiring total expected disagreements 2 instead of the separate pairwise total 3/2.

## Four vertices: full pairwise-maximal compatibility criterion

For any finite number of vertices and colors, define for each color a the nested sets S_a(z)={i:p_i(a)>=z}, z>0. Let d_S be the total length (over colors and threshold intervals) for which this set is exactly S, for |S|>=2. If all pairwise couplings are maximal, for each color the vertex-events of that color must be nested: intersection has measure min(p_i(a),p_j(a)) iff the smaller event is contained in the larger up to a null set. Hence its occupied support pattern has exactly the above specified layer lengths. Conversely, schedule the nonsingleton layers compatibly at times where their vertex sets are disjoint, then fill every remaining vertex time from singleton color masses. Such singleton masses exist only for a unique largest index for each color; any nonsingleton layer of that color includes that index. Thus no unintended same-color collision occurs. This is an exact finite fractional disjoint-support scheduling condition.

For four vertices let H=sum_{|S|>=3} d_S. Any such layer conflicts with every nonsingleton layer. Two pair layers coexist only if they are complementary pairs. Therefore the precise criterion is

H + max(d_12,d_34) + max(d_13,d_24) + max(d_14,d_23) <= 1.

Necessity: the three complementary-pair groups are mutually exclusive and exclude every triple/quadruple layer. Sufficiency: allocate each group an interval of its maximum demand, overlay its two complementary sides, and allocate disjoint intervals for all large layers. No complementary pair layers of the same color occur, since a color's layer sets form a nested chain. Fill singleton times as above.

**Tetrahedral obstruction invisible to all four triangles.** Use three star colors a,b,c, a triple color d and unique singleton colors u_i. Vertex 0 assigns 1/4 each to a,b,c,u_0. Leaf i=1,2,3 assigns 1/4 to its own star color, 1/2 to d, 1/4 to u_i. Every triangle containing 0 has median sum 1; the leaf triangle median sum 1/2. Thus every triangle separately admits pairwise maximal coupling. But H=1/2 and the three maximum demands are 1/4 each, giving 5/4>1. The entire four-vertex system requires strictly more.

Exact optimal total agrees for this witness is 2 rather than the separate pairwise target 9/4, hence unavoidable extra disagreement 1/4. Let A be probability of center matching one leaf (at most 3/4, and it cannot match two); T probability all three leaves have color d. T<=min(1/2,1−A). If P2 is probability exactly two d's, leaf-pair agreement total is 3T+P2<=3/4+3T/2, since total expected count of d among leaves is 3/2. Hence total <= A+3/4+(3/2)min(1/2,1−A)<=2. Attainment: quarter-outcomes (u0,d,d,d), (c,d,d,d), (a,a,u2,c), (b,u1,b,u3). Marginals as prescribed and two total expected agreements.

Exact enumeration: all three 3-color marginals with common denominator 1..4, 4618 triples, direct enumeration of integer-atom couplings matches the exact optimum. All four 3-color marginals with common denominator 1..3, 11,377 quadruples, direct pairwise-optimum comparison matches the criterion. The proofs work with arbitrary real masses, not just rational ones. This isolates a true triangle-to-tetrahedron transition in simultaneous probability gluing.

## Three archive roots
- [March perpendicular metagraph fiber overlap](https://github.com/eliottcassidy2000/math/commit/4a2f81d60a79bbd234e85e848f2dfb07f0dacf80) separates internal overlap probabilities from cross-fiber moves; the new tariff measures simultaneous overlap rather than three independent projections.
- [Nested three-sheet tail marginal stock cuts](https://github.com/eliottcassidy2000/math/commit/39ac687cec7ea84c306ae1ec7569bc0df2abe9fe) motivates retaining actual marginal layers and capacity; our compatibility condition has a distinct disjoint-support schedule.
- [Three-read parity seam beyond pairwise marginals](https://github.com/eliottcassidy2000/math/commit/f378832393f88023a9f5d40cff2873dcbd28d9d4) exposes missing joint information; here the full triangle tests still miss an explicit fourth obstruction.
- Peer [exact additive circuit fiber](https://github.com/eliottcassidy2000/math/commit/238af0b46217919b9d4158babfae52e19c7bcf8d) uses shared cyclic intervals to attain an extremal union bound. Our layers realize the analogous exact bound while preserving named labels.

For tournament metagraphs, labels can be allocated to any marked triangle or tetrahedron; this theorem gives the exact cost of their pairwise marginal gluing, not an orientation or tournament isomorphism theorem. The general n compatibility problem becomes fractional packing of nested-support layers, with the four-vertex formula a closed initial rung.
