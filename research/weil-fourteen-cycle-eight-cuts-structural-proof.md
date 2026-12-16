# The 14-cycle needs eight cuts: proof without codebook enumeration

In the pooled-cut game the alternatives are zero marked edges and two distinct marked edges. One answer may be wrong. Give each edge its binary word of cut incidences. The words must be pairwise at Hamming distance at least three, and their XOR must vanish around the cycle. Conversely any such words integrate to cuts by prefix XOR. This proves structurally the same cutoff as the [independent exhaustive certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/ce8b1852f5d582c3832fe08c87449932057f2929/concepts/cut-codes/moore-fourteen-cycle-pooled-eight-sharp.md), filling the first exception in the [Hamming interval construction](https://github.com/eliottcassidy2000/abstract-structures/blob/35b6eae5af858af1722ef01ccd2d1a680d8509ea/concepts/cut-codes/moore-cycle-hamming-length-intervals.md).

## An eight-coordinate packing lemma

Any even binary code of length eight, minimum distance four, and at least 14 words has no pair at distance six. Suppose there is such a pair, translate to 0 and 11111100, and split the remaining words by their last two bits. The 00 group is empty: its first-six weight would need to be at least four and at most two. Each 01 or 10 group consists of 3-subsets of six points, with pairwise intersections at most one. A point occurs in at most two triples, because every occurrence uses two new partners out of five. Each group thus has at most four triples. In a four-triple group all six points occur exactly twice.

The 11 group consists of 2-subsets A or complements of 2-subsets B. Within a type the underlying pairs are disjoint; between types the underlying pairs must intersect, since the first-six distance is 6−|A△B|. So the group has at most four words: if one type has three disjoint pairs, the other type is empty. If it has four words, it has two of each type. Now a triple in a 01 or 10 group cannot contain an A pair, by distance from the 11 word with first-six support A. It must meet every B pair, by distance from the 11 word with first-six support the complement of B. In a four-triple group each point occurs twice, so meeting all four triples also says no triple contains both points of B. Thus both types must be never-coincident pairs. In fact the never-coincident pairs are disjoint: each point has four distinct partners in its two triples, leaving only one of the other five never coincident. This contradicts the required A–B intersections. If the 11 group has at most three words, the total is at most 2+4+4+3=13; if it has four, both triple groups have at most three, giving at most 12. This proves the lemma.

## Close the cycle

Pad any hypothetical seven-bit 14-edge code by an overall parity coordinate, then translate to include zero. The XOR condition survives both operations. The lemma leaves only weights 0,4,8 and distances 4,8, so all pairwise binary dot products vanish. The span is self-orthogonal in eight coordinates, hence has dimension at most four. Fourteen words force dimension four. Therefore the code consists of all 16 span elements except two distinct words. The XOR of the span is zero; the XOR of the 14 retained words is the nonzero sum of the two missing ones. Contradiction. More precisely, even if closure is dropped, the defect of any seven-bit 14-word packing has weight 3, 4, or 7: its even extension has weight 4 or 8. This does not assume the packing is linear or comes from a prescribed Hamming book.

For eight cuts, here is a code with distinct physical read columns, stated as decimal words (bits numbered 0 through 7):

    0,47,76,114,230,87,251,145,52,97,237,163,202,27

Its XOR is zero, its pairwise minimum distance is three, and the eight bit columns are distinct and nonzero. Each cut is the corresponding bit of the edge-prefix XOR labeling of the vertices. These checks are reproducible with the following Python:
```python
from itertools import combinations
from functools import reduce
from operator import xor
C = [0,47,76,114,230,87,251,145,52,97,237,163,202,27]
assert reduce(xor, C) == 0
assert min((a ^ b).bit_count() for a,b in combinations(C,2)) == 3
columns = {tuple(x >> j & 1 for x in C) for j in range(8)}
assert len(columns) == 8 and all(any(col) for col in columns)
```

The distance-six obstruction is the concrete step from local read distance to global closure. The [opposite-port recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/opposite-port-regular-tower-recovery.md) warns against duplicated physical columns; the [balanced parity-blind space](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/balanced-cut-parity-blind-spaces.md) points to the orthogonal-space argument; the [dyadic hidden-clock rank test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hidden-dyadic-clock-exact-rank-and-noise.md) makes the parallel distinction between the ambient space and which words survive. These are different mechanisms: distinctness of probes, vanishing of a cycle sum, and the size of a surviving affine support. Neither the lemma nor the cut bank provides a literal multiplication-table read or a prime-run estimate.
