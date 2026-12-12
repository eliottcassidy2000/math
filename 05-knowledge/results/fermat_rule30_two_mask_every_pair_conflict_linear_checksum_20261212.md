# The two Rule 30 masks need the full distinct-column checksum bank

Proved for all ring widths w≥7, with exhaustive finite certificates for 7≤w≤15. See the [Rule 30 local update](https://writings.stephenwolfram.com/2019/10/announcing-the-rule-30-prizes/), [Hadamard's two-mask inverse](https://github.com/eliottcassidy2000/math/blob/d9f83452f474ed0551fe89b31f549f1bf4f9353e/05-knowledge/results/hadamard_rule30_two_masks_exact_inverse_20261212.md) (quotienting the two even alternating rows), and Euler's single-cell erasure witnesses in the research thread. These are ring observer results, not fixed-seed center-column claims.

Set D(x)=(x≪1) OR (x≪2) with cyclic shifts, and write M(x)=(D(x),D(x XOR D(x))). Mask cells carry both a position and a layer.

**Exact difference theorem.** For every nonempty set of one or two distinct mask cells, there are valid masks whose bitwise difference is precisely that set. The result is about distinct attainable *masks*, so the even alternating input exception is not involved.

**Checksum theorem.** The minimum number of trusted systematic binary linear checksum bits that repairs any two erased mask cells, or one unknown erroneous mask cell, is ceil(log2(2w+1)). If the checksum bits themselves are also exposed to the same error or erasure, the minimum is the least k with 2w+k≤2^k−1. Allowing arbitrary nonlinear tags with trusted delivery can save at most one bit; we do not settle whether that bit can be saved.

## Two-cell witnesses on rings of arbitrary width

Work first on the zero-padded line of nonnegative bit positions. A board x and a board y are listed as bitset integers, with least significant bit at position zero. For singletons, (9,11) gives just layer 0 position 3, and (5,7) gives just layer 1 position 3. Direct application of D on the line gives xor masks (8,0) and (0,8).

For two positions with cyclic separation at least eight in both directions, translate the appropriate singleton boards and take the union on each side. Each input gadget lives within four positions and its whole two-layer output within eight positions, so the translated output cones are disjoint. No interaction term is possible, because every output depends only on the preceding four sites (the longest displacement is four). This realizes the two chosen differing cells.

Otherwise choose a cyclic order with separation k≤7. Each entry below is x,y,j, giving exactly cells (a,j) and (b,j+k) for the indicated layers a→b. The entry 0→1,k=0 includes the two layers at the same position. On the line these identities can be checked by two OR and XOR operations. All input supports end by position 10 and output supports by position 14, so they transplant to any w≥16 by rotating j to the first required cell.

a→b | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7
---|---|---|---|---|---|---|---|---
0→0 | — | 17,21,3 | 35,49,3 | 73,85,3 | 137,203,3 | 273,403,3 | 553,811,3 | 1097,1611,3
0→1 | 2,3,1 | 9,13,3 | 1,3,3 | 41,53,3 | 81,115,3 | 169,213,3 | 329,459,3 | 649,907,3
1→0 | 2,3,1 | 19,23,3 | 39,43,3 | 69,103,3 | 141,207,3 | 277,407,3 | 549,807,3 | 1093,1607,3
1→1 | — | 11,15,3 | 23,27,3 | 43,55,3 | 87,107,3 | 165,231,3 | 325,455,3 | 645,903,3

Small-width certificate, Python 3 (only distinct outputs are stored). Each assertion has been independently replayed through width 17 in JavaScript.

```python
from itertools import combinations
for w in range(7, 16):
    one = (1 << w) - 1
    def rot(x, k):
        return ((x << k) & one) | (x >> (w-k))
    def D(x):
        return rot(x,1) | rot(x,2)
    words = {D(x) | (D(x ^ D(x)) << w) for x in range(1 << w)}
    diffs = [1 << i for i in range(2*w)]
    diffs += [(1 << i) | (1 << j) for i,j in combinations(range(2*w),2)]
    assert all(any((v ^ d) in words for v in words) for d in diffs)
```

## Why the usual checksum lower bound is sharp on this structured image

A binary linear checksum has a column for every mask cell. The singleton witnesses force no zero column. The pair witnesses force all columns distinct: otherwise the two masks are indistinguishable after erasing the chosen cells with the checksum held fixed. The same logic applies to single unknown errors because the two systematic words would be within distance two. Conversely distinct nonzero columns distinguish every candidate difference of one or two cells. If the checksum bits are also exposed, the parity check on the full word appends the k unit columns. Each mask column must avoid them as well: a singleton witness whose mask column is a unit has two differing systematic cells (one mask, one checksum). These conditions are also sufficient by the usual distance-three argument. This accounts for the two exact minima.

For a nonlinear trusted tag, distinguish a clique of pairwise mask distances ≤2. At even width the all-one pair of masks comes from alternating input, and all w rotations of a single zero in the first mask with the second all ones occur. An input realizing one is 1 on site 2 and all odd sites at least 3, and 0 elsewhere. This is a clique of w+1. At odd width the input 1 on even sites and 0 on odd sites yields first mask all ones and a single zero in the second; rotate for a clique of w. Thus the tag needs at least ceil(log2(w+1)) bits for even w and ceil(log2 w) for odd w, one less than the linear optimum in each case. These bounds count adversarial masks, not the typical inverse stretch after a noisy observation.
