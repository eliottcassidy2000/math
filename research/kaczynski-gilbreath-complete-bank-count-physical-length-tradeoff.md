# Complete Pascal bank: sharp count-versus-physical-length tradeoff

2026-12-23. The all-radix paired-prime signature bank (1554a16ed089f799dc174a940dab1288d7c7d10b), Euler's optimal arbitrary-pair count (07e0f624c04abd0c51c16d971c55a2b7fc5e1c68) and adjacent-order tariff (234a8814ce7be5e221def5f7720ce5cae6b61820) now admit a sharp interpolation in order of magnitude. This prices parity queries, not the full nonlinear Gilbreath target.

Let W=2^d−1, d>=2. The physical component roots have complete nonzero d-bit signatures in descending numeric order W,W−1,...,1. Pair-XOR queries cost one read each and physical length equal to the difference of their root indices, thus |x−y| for labels x,y (if using actual two-gap root positions, multiply all lengths by two). Read graph components must partition the signatures into zero-XOR blocks. Let
  R_0=3*2^(d−2)−1
be the optimal adjacent-only count. The absolute minimum count is R_*=W−floor(W/3). For integer savings 0<=q<=R_0−R_*, let L_min(q) minimize cumulative physical span length among banks of at most R_0−q pair reads.

**The exact scale is Theta(W+q²), with absolute constants uniform in d and q.** In fact
  L_min(q) >= max(R_0, (4q+1)(4q+2)/2).
This shows why reducing the number of logical reads to the minimum can require quadratic physical reach, even though a linear-length adjacent bank exists.

## Lower bound: the triangle range law

Any read graph can have redundant cycle edges removed, leaving a forest with the same component partition and no larger count or span length. More generally if it has at most R reads it has at least Q>=W−R components. Each is a nonempty zero-XOR set of distinct nonzero vectors, hence size>=3. If T of them are triples, then W>=3T+4(Q−T), so
  T>=4Q−W>=3W−4R>=4q+1.
For a zero-XOR triple x<y<z, z=x XOR y. If k is the leading-bit index of z, then y shares that leading bit and x lacks it. If j is the leading bit of x, j<k and z has bit j=1 while y has bit j=0. Thus x<2^(j+1), z>=2^k+2^j>=3*2^j, and z−x>z/3. Any connected read graph on those three positions has span sum at least z−x (path between extremes or line MST). Order the T distinct triple maxima as z_1<...<z_T. At least 3i distinct labels lie at or below z_i from the first i triples, so z_i>=3i. Summing the span inequalities gives L>=T(T+1)/2, as claimed.

Independently every physical cut with nonzero XOR of the signature prefix needs at least one read crossing it, because otherwise all graph components are confined to the two sides and that prefix XOR would be zero. Sum over cuts; this lower bounds span sum by exactly R_0 (the adjacent bank achieves it). The two lower bounds are simultaneous.

## Construct matching upper scale

For an even-dimensional low subspace of size W_s=4^s−1 (2s<=d), use its F4 line partition into W_s/3 zero-XOR triples. In the physical numeric order occupy the low interval [1,W_s]. For each line, read two edges connecting its three ordered roots; physical cost at most W_s. Outside this low interval, partition the remaining consecutive numeric blocks {4t,4t+1,4t+2,4t+3} into adjacent-read components. Their XOR is zero and each costs 3 reads and 3 length units. Since 4^s is a multiple of4, the outer partition is exact. Compared with the all-adjacent optimum, the number of reads saved is
  q_s=(4^(s−1)−1)/3,
and total length at most W+W_s²/3.

For q=0 use the adjacent optimum. Otherwise choose the smallest s with q_s>=q whenever possible. Then q_s<4q+1, and W_s=12q_s+3<48q+15, giving length O(W+q²) with no dependence on d. This may save slightly more than q reads, which is allowed in L_min(q). In even d the largest s=d/2 realizes the minimum logical count exactly.

For odd d=2s+1, the largest even low subspace saves q_s, while the total possible saving is 2q_s. If q>q_s, use the full count-optimal partition: write the space as F_2^3⊕F_4^(s−1). Partition the nonzero quotient into F4 lines; for each quotient line lift using triples (u,v),(Tu,omega v),((I+T)u,omega²v), u∈F_2^3, where T is multiplication by an element of F_8 distinct from0,1. Both T and I+T are invertible, so the triples partition all nonzero quotient fibers. The remaining Fano shore partitions into a triple and a four-set. Connect ordered vertices of each block, with length at most W per block. Total length <=W². In this regime W=24q_s+7<24q+7, so again length O(W+q²). This covers all allowed q, including d=2,3 where the saving range has no positive q.

## Consequences

- The minimal logical count is about 2W/3. At that budget q about W/12, so physical span sum is necessarily Theta(W²), not O(W).
- A bank with O(W) span sum can save at most O(sqrt W) reads compared with the adjacent bank, and the low-subspace construction attains that scale up to fixed constants.
- The result transfers without alteration to every actual paired-prime window in the complete-bank construction; only root distances are scaled by two. It can help choose between read count and physical locality instead of conflating them.

This is an exact use of ordered F4/Fano line seams (count), Young-boundary locality (length), and the marked cycle-space query cone (what a component actually recovers). The proof shows how the abstract 3-to-5 geometry imposes a real resource tradeoff across infinitely many finite dimensions, not merely at one Fano example.
