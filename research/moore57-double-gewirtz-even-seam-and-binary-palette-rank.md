# Double-Gewirtz Moore grids: every double mark closes into circuits

**Conditional on a degree-57 completion with two Gewirtz marks at the same edge.** Unlike the rank-55 overlap sieve, the pointwise test here does not assume a common palette. It does not exclude all grids or any one of the 13 totals by itself.

Let (B) denote adjacency on the (56\times56) edge-rooted grid, (H,K) the two marked Gewirtz adjacencies, and (M=J-I). As in the [two-mark congruence](https://github.com/eliottcassidy2000/math/blob/28a525faa6b9e0c308430ba0273c44d11f2353b7/research/moore57-double-gewirtz-edge-overlap-congruence.md), (B) commutes with (C=H\otimes K), and (B^2+B=55I+M\otimes M). Put (d(v)=(BC)_{vv}), the number of neighbors doubly marked at (v). Then
[
 (BCB)_{vv}=(CB^2)_{vv}=100-d(v).
]
The first expression counts ordered pairs of neighbors of (v) related by (C). Since (C) is symmetric and loopless, it is twice an integer. Thus **every (d(v)) is even**, not just their sum. The doubly marked grid edges are an Eulerian subgraph (they split into edge-disjoint circuits of length at least five). In a fixed row (i), only the ten row strips with (H_{ij}=1) are needed: XOR the 56-bit words (a\mapsto K[a,P_{ij}a]) on those strips. The answer must be zero. The transpose gives the column test.

There is also an exact integer check when both full marks are known in a star. Take the bijection of row slots to column slots defined by the 55 grid neighbors of (v=(i,a)), extending it by sending (i) to (a). Pull (K) back along this bijection. Its overlap with (H) is ((100-d(v))/2+d(v)=50+d(v)/2) undirected edges: the first term is the overlap off the anchor and the second consists of edges at the anchor. Every star overlap is therefore one of 50 through 55 and determines that star's double seam degree. These checks retain addresses unlike a census of displacement sizes.

## A rank veto for the common palette
Under the [rank-55 palette hypothesis](https://github.com/eliottcassidy2000/math/blob/590c2a8b04180c70dad0c2378219077e6d21dd06/research/moore57-rank55-double-gewirtz-two-overlaps_20261216.md), write the paired color permutations as (Q_k,P_k). Define binary (56\times55) matrices (U,V) with (U_{ik}=H[i,Q_k i]), (V_{ak}=K[a,P_k a]). The double degree parity gives (UV^T=0) over (\mathbb F_2). Each matrix row has exactly ten ones, since a palette star covers each other slot exactly once. The even-weight subspace of the 55-dimensional binary color space is nondegenerate for the ordinary dot product: its ambient orthogonal complement is the all-ones line, of odd weight. Consequently
[
 \operatorname{rank}_{2}U+\operatorname{rank}_{2}V\le54.
]
In particular two palettes each having binary marked rank at least 28 cannot be paired by any color bijection, even if the displacement counts satisfy the scalar congruence. Over the integers the colored dot products must in addition lie in \(\{0,2,4,6,8,10\}\). Any one nonzero bit in the XOR star test is a rejection certificate using only ten named strips.

Sources for the transfer: [Rule 90 and the Berggren pentagon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md) keeps a binary seam separate from its integer lift; [Gewirtz/Golay pair shells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clebsch-gewirtz-pair-shell-golay-flag-bridge.md) keeps individual addresses; [antipodal CRT blind trades](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-parity-in-crt-blind-trades.md) distinguishes pooled counts from pointwise parity.
