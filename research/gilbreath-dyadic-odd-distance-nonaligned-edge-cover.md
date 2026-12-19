# Odd-distance physical banks without the alignment condition

[Hardy's sharp odd-distance construction](https://github.com/eliottcassidy2000/math/blob/50278adead3131eb85044065a991e9c0ff8d6efa/research/hardy-gilbreath-dyadic-sharp-odd-distance-fault-banks.md) uses one new stride b=2·4^m as a perfect matching, when the number n of vertices is divisible by 2b. For arbitrary n>=2b, one can instead add a minimum **edge cover** of that stride. Write n=qb+r with 0<=r<b and let 
`o = r` if q is even, `o = b−r` if q is odd.
The resulting bank has distance 2m+3 with exactly
```
((2m+3)n+o)/2 reads.
```
Thus the price above the rounded singleton-degree bound is floor(o/2). For the two-error bank with strides 1,2,4,8 this is at most four reads for every n>=16. It attains the unrestricted lower bound when o is 0 or 1, including n congruent to 0,1,15 mod 16. If the even bank is held fixed and only stride-b reads are added, the count is optimal for every n>=2b.

## Construction and exactness within this extension

Keep the [even bank](https://github.com/eliottcassidy2000/math/blob/cdb669edadb97a005a1360ca029b072e84050f4e/research/erdos-gilbreath-dyadic-multidepth-sharp-even-fault-banks.md): the stride-one cycle and m residue-cycle banks. It is (2m+2)-regular. On vertices represented by 0,...,n−1, stride b gives b disjoint paths, with r paths of order q+1 and b−r of order q. Each order is at least two. For a path of even order, use a perfect matching. For odd order, match adjacent vertices except the last, and cover it with the final edge. Hence the added edge count is (n+o)/2.

If a nontrivial cut has an edge of the cover crossing, the even bank already supplies 2m+2 edges. Suppose otherwise. If the cut splits a class in the largest residue bank, each residue bank contributes at least two; to fail, the first cycle must cross exactly twice and each residue bank exactly twice. The first condition makes both shores cyclic intervals. Because the cover touches each vertex and none of its edges cross, each shore contains both ends of a stride-b edge. Their cyclic distance is b, since n>=2b. So each shore contains at least b+1 consecutive vertices and hence both parities (also when n is odd; the only same-parity adjacency is the wrap edge). The first residue bank therefore has two split cycles, supplying four, a contradiction.

If the largest bank does not split a class, let j be the first bank with all classes monochromatic, of modulus b_j=2·4^(j−1). The nonconstant b_j-periodic coloring supplies two crossings per complete stride-one period, of which at least floor((n−1)/b_j)>=8·4^(m−j)−1 are present. The earlier j−1 cycle banks contribute two each, more than enough. This is the same periodic-cut branch as the aligned proof.

Finally, adding only stride-b reads requires incidence at every vertex, by the degree of the fixed even bank. The only extra physical stride-b edge not already considered is (n−b,n), with n identified with 0. When r>0 it joins an end of the residue-r path to an end of the residue-zero path. Those paths have consecutive orders q,q+1, so merging them does not improve the sum of their two minimum cover counts. When r=0 it closes the residue-zero path into a cycle, whose minimum cover count is unchanged. Thus (n+o)/2 is the exact minimum addition. No optimality is asserted for redesigning the even bank when o>=2.

The [dyadic fault-cost classification](https://github.com/eliottcassidy2000/math/blob/ef05ff7120f32796d53e5c05c9e29fdc13e9f44d/research/heraclitus-gilbreath-seam-read-selection-and-dyadic-fault-cost.md), [named seam rank](https://github.com/eliottcassidy2000/math/blob/2160db3b33cbd42c793cb3c2a10293bd6e247192/research/hardy-gilbreath-seam-rank-binary-decimation.md), and the [marked Petersen split-bank](https://github.com/eliottcassidy2000/math/blob/7f733c5691edaa91b360e52a66ed0c2e0b35fe1f/research/petersen-charge-single-spoke-ternary-binary-seven-pairs.md) make the same distinction between dimension, physical access and robust cut coverage. The model still presupposes a certified binary seam.

An independent exact minimum-cut replay checked all lengths from 16 through 26 at distance five and 64 through 98 at distance seven.
