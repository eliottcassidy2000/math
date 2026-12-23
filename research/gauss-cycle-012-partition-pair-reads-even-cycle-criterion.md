# Sharp partition reconstruction from named sizes and pair reads

Cycle 27/223, 000012 (financial cryptography topic excluded). Standalone finite combinatorics of the partition Gram carrier.

An unknown set partition on N labels is given by the size of the block containing EACH named label. Additional reads ask whether two named labels belong to the same block. A fixed graph of reads universally reconstructs the partition if and only if its complement has no even simple cycle.

## Proof
Necessity: if unqueried edges contain an even cycle, use the two alternate-edge perfect matchings on that cycle as pair-block partitions, leaving other labels singleton. Named block sizes agree and queried pair answers agree, but the two partitions differ.

Sufficiency rests on this stronger lemma: the symmetric difference graph of ANY two distinct equivalence relations with equal per-vertex block sizes contains an even simple cycle. Color edges exclusive to the first partition red, exclusive to second blue. Each vertex has equal red and blue degree. If there were no even cycle the nontrivial components would be odd cacti: every 2-connected block with more than two vertices is an odd cycle. Indeed, a 2-connected block not a cycle has a theta (a cycle with chord or a path outside joining two distinct points), and two of its three internally disjoint paths have the same parity, creating an even cycle.

Take a leaf block of a nontrivial connected component. It cannot be a bridge, since its leaf endpoint would have degree 1. If it is an isolated odd cycle each vertex has degree 2 and colors must alternate, impossible. Otherwise it is an odd cycle with only one vertex v attached to other blocks. Color alternation at all other vertices forces the two cycle edges at v to have the same color, say red. Let a,b be its two neighbors on the cycle. Equivalence transitivity in the red partition makes a,b equivalent there. For a triangle, the third edge cannot be blue, and if red both a,b lack blue degree, contradiction. For a longer odd cycle, a,b are nonadjacent in the discrepancy graph (a chord would create an even cycle). Thus they are equivalent in BOTH partitions and have identical discrepancy neighbors. But their two cycle neighborhoods differ, and neither has any external edge. Contradiction. This proves the lemma and sufficiency.

## Exact universal optimum
An even-cycle-free graph on N vertices has at most floor(3(N-1)/2) edges. In each connected block-cactus, edges = vertices-1 + number of cycle blocks, and each odd cycle adds at least two vertices. Equality is attained by triangles attached along shared vertices, plus a leaf if needed. Hence the exact minimum number of fixed pair reads is
 C(N,2)-floor(3(N-1)/2).
At N=4,5,6,7 the counts are 2,4,8,12 respectively. Extremal connected omission charts use triangles and at most small slack (odd cycles longer than triangles cost additional vertices). This is a degree-2 odd-cycle obstruction that applies to ALL partition block sizes, not only the matching sector.

## Exact replay
Enumerated every set partition through N=7 by restricted-growth words, grouped by per-vertex block-size vector. Of the 1473 distinct unordered equal-vector pairs at N=2,...,7 (0,0,3,15,195,1260), every discrepancy graph had an even simple cycle by DFS. Proof above is all-order.

## Archive joins
- [Berggren odd-Moore cactus over one field](https://github.com/eliottcassidy2000/math/commit/2521618a9401c96b0dfdee35843f95a4f2cacc32): odd cactus is precisely the maximum omission shape, not a claim about all unit-distance graphs.
- [March anti-automorphism odd directed cycle analysis](https://github.com/eliottcassidy2000/math/commit/2ec047645d17572ec471152a1c6b537f1d0cf32c): a named odd cycle cannot carry arbitrary alternating decisions; our red/blue equivalence transitivity makes the obstruction universal.
- [Moore 57 split matching obstruction](https://github.com/eliottcassidy2000/math/commit/352fdb9ffc9008cd2e4274dbd02d8ab233968e1f): partition constraints make individual pair matchings insufficient; here all admissible omissions are characterized.
- [Peer minimum adjacency anchor bank](https://github.com/eliottcassidy2000/math/commit/a163eaf01e692aa83e869b757c5676ad1a504ef7): exact minimum anchors in known tournament fibers versus universal omitted-edge geometry for unknown equivalence partitions. Named sizes required; no cryptographic claim.
