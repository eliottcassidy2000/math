# Exact joint prefix storage for the Gilbreath 1440 erasure witness

This starts from the [48,48,32 single-window coloring and triangle/matching certificate](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md). It resolves the average-cost question for independent copies, not just the largest-class bound. The archive's [observation and gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), A06, distinguishes gluing local choices from merely knowing their individual costs. Here the right gluing datum is which local triangle/isolated sector a word belongs to, not its individual optimal prefix.

## One erasure in each window: all partial sums are sharp

A window has 128 equally likely switch words. The confusion graph splits into two parts with **no edges between them**. The triangle part T consists of the three nonisolated words from each of the 32 local four-word groups, so |T|=96; I consists of the 32 locally isolated labels. To see that no extra edges couple the parts, within each group use the certified triangle-plus-isolated graph, and outside the group all remaining edge masks preserve bits 1 and 5. The cited one-window trit colors each triangle with all three colors. The matching on I is spanning, and I is bipartite: on I the only allowed masks are single-bit flips in positions other than 1 and 5. Thus T partitions into 32 cliques of size 3 and has a balanced 3-coloring; I partitions into 16 cliques of size 2 and has a balanced 2-coloring.

For m independent uniform windows with up to one announced phase erasure in **each**, the confusion graph is the strong graph product: two tuples are adjacent iff every coordinate is equal or adjacent and at least one is adjacent. This relies on the independent choice of successful phase vectors in the separate windows. The separately stored joint checksum is read reliably, or can be the sole missing report while all phases are present.

A marked sector with k triangle coordinates has a clique partition into cliques of size M_k=3^k·2^(m−k), obtained by taking products of the named cliques. It also has a balanced proper coloring with M_k colors, obtained by taking tuples of the local colors. A union of t independent classes covers at most min(t,M_k)/M_k of this sector by the clique partition. This holds for *every* sector and is achieved simultaneously: label each sector's local colors with the common initial segment 1,…,M_k. There are no edges between different sectors. Consequently the global class-size vector from this palette reuse majorizes every admissible coloring, with the exact probabilities
```
p_j = 8^(−m) · sum_{k: j ≤ 3^k 2^(m−k)} binom(m,k)·2^k,
       1 ≤ j ≤ 3^m.
```
Huffman coding this integer weight list is globally optimal among all binary prefix checksums, even those using more labels. Indeed, assign any proposed code's shortest lengths to its largest classes. Partial summation and majorization show that assigning those lengths to the new vector (padding it by zeros) cannot increase cost, and unused codewords can be removed.

At m=2 the weights are (9,9,9,9,8,8,4,4,4)/64. Huffman merges have total 200/64 = **25/8 bits**, vs 13/4 if the local optimal prefixes are concatenated. At m=3 the answer is 595/128 vs 39/8. The length is in bits per entire joint checksum, not per window.

## The entropy lower bound misses half a logarithm

Let K have the Binomial(m,3/4) law of the number of triangle coordinates. Given K, the optimal palette label J is uniform on 1,…,M_K. Hence
```
H(J) = m(1/4 + (3/4) log₂ 3) + H(K) − H(K | J).
```
The last conditional entropy is bounded absolutely. From J estimate K by Q=max(0,floor(log_{3/2}(J/2^m))). Then Q≤K and, for integer t≥1, P(K−Q≥t | K)≤(2/3)^(t−1): if K<t the event is empty, otherwise J must be less than M_K(2/3)^(t−1). The entropy of a nonnegative integer with this uniform mean bound is bounded (compare with a geometric distribution). Thus H(K|J)≤H(K−Q)=O(1). Stirling's estimate gives H(K)=(1/2)log₂ m+O(1), and optimal prefix length lies between H(J) and H(J)+1. Therefore the exact optimal mean is
```
m(1/4 + (3/4) log₂ 3) + (1/2)log₂ m + O(1).
```
The extra term is the cost of not supplying the number of triangle coordinates for free. It is not an independent charge per window.

## One erasure across the whole batch is a different graph

If there is only one phase erasure *in total*, the graph is the Cartesian product instead. In any sector with at least one triangle coordinate, partition into triangles by varying just that coordinate and fixing the rest; a class takes at most a third. Sum the proper local colors modulo 3 to attain balanced thirds in each such sector. In the all-isolated sector use the parity of the local bipartition labels; a spanning matching there gives the sharp half-cap. That sector has probability s=4^(−m). Reuse the two bipartite labels as two of the three existing labels. The resulting probabilities (1/3+s/6, 1/3+s/6, 1/3−s/3) majorize every checksum partition, by the sharp first- and second-partial-sum bounds for each sector. The exact mean is **5/3−4^(−m)/6 bits**, tending to 5/3 rather than growing linearly. At two windows it is 53/32.

## Integer replay

```python
from heapq import heapify, heappop, heappush
from math import comb
def optimum(m):
    w = [sum(comb(m,k)*2**k for k in range(m+1)
             if j <= 3**k*2**(m-k)) for j in range(1,3**m+1)]
    assert sum(w) == 8**m
    total = 0
    heapify(w)
    while len(w) > 1:
        z = heappop(w) + heappop(w)
        total += z
        heappush(w,z)
    return total, 8**m
assert [optimum(m) for m in range(1,5)] == [(13,8),(200,64),(2380,512),(25181,4096)]
```

These are exact finite observation results on the Cartesian or strong products of a fixed synthetic phase witness; independence of actual consecutive-prime windows and the Gilbreath leading wall are not conclusions.
