# Exact copied comparison cost for a known Gilbreath reserve

Extend the [clique-sharing bound](https://github.com/eliottcassidy2000/abstract-structures/blob/b9eadc2a5ffc0550ad387087e7ee80881adb9717/abstract-concepts/gilbreath-tail-reserve-clique-sharing-exact-fault-cost.md) from its equality subsequence to all distances d≥max(1,k−1), apart from one small exception. This is the fixed pair-XOR test for a particular row with k minority positions, against all rows with reserve below k. Independently corruptible copies of named pair reads are allowed. In particular d=2t+e+1 suffices and is necessary for correcting t wrong and e erased reports in this binary decision.

With at least d+k majority positions, the exact cost is
[
  leftlceil ((k+1)d+k-1)/2ightceil.
]
The only exception in this range is k=3,d=2, where the true answer is six rather than five. Examples off the previously solved subsequence: k=3,d=8 takes 17 (versus 21 distinct reads); k=4,d=6 takes 17 (versus 18 distinct reads).

## Lower bound

Let W be the number of minority-minority reports, B the number crossing to the majority, Z the number within the majority, and E their sum. A singleton minority flip shows 2W+B≥kd and E≥kd−W. Flipping all k minority positions shows B≥d≥k−1. Choose at most k−1 majority positions incident to at least k−1 of those B reports, and flip them as well. This still produces a row of reserve below k. Its report difference has size at most B−(k−1)+Z. Consequently E≥W+d+k−1, giving the claimed bound.

## Construction

In the minority clique give each edge weight r=floor((d−1)/k) and add an unweighted graph H, where s=d−1−rk. Take exactly floor((k−1)s/2) edges in H and maximum degree at most s. Such a graph exists: among graphs with that many edges minimize the sum of squared degrees. If degrees differ by at least two, move an edge from a higher-degree vertex to a lower one using a neighbor exclusive to the former. This strictly improves the sum. The resulting maximum degree is at most the ceiling of the average, hence at most s. Give each minority vertex enough private majority leaves to reach total degree d; no other edges are needed.

For a set S of a≥1 flipped minority vertices let w(S) count the internal reports. Complement any putative bad word, if needed, so it has fewer than k ones. At most a−1 majority leaves can then have been flipped, and the report distance is at least ad−2w(S)−(a−1). To prove the target distance, it is enough that
[
  2w(S) le (a-1)(d-1).
]
It holds for a=1 or k directly. Otherwise it amounts to 2e_H(S)≤(a−1)(r(k−a)+s). When r≥1 and s≤k−2, use 2e_H(S)≤as and (a−1)(k−a)≥k−2. When s=k−1, even r=0 works by the simple-graph bound 2e_H(S)≤a(a−1) and a≤k−1. These cover d≥k, including k=1 (no intermediate cases).

At d=k−1, k≥4, use r=0 and take H to be the complement of a path on k vertices. It has exactly (k−1)(k−2)/2 edges and maximum degree at most k−2. Sets of size at most k−2 use the simple-graph bound. A (k−1)-set misses at least k−3 edges of its complete graph, which is at least (k−2)/2, giving the same inequality. At k=2,d=1 use two distinct leaves, one per minority vertex.

The number of minority reports is W=floor((k−1)(d−1)/2). The number of leaves is B=kd−2W, either d+k−1 or d+k. Thus the exact lower bound is attained. At k=3,d=2, cost five would force W=1, B=4, Z=0 and all minority degrees equal to two. Flip the endpoints of the unique minority edge and one majority vertex attached to one endpoint: the reserve goes below three, but the distance is at most one. Two private leaves per minority vertex do attain six.

For an independent check in the high-distance range, the subset inequality was tested for all 310,998 nonempty center subsets across 1≤k≤12 and k+1≤d≤4k+5 using the degree-square balancing algorithm, then checked symbolically above. The growth of d measures adverse reports, not depth in the prime triangle. The construction does not show that actual consecutive primes provide the required reserve in the first place.
