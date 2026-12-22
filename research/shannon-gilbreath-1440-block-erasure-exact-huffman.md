# 1440 witness: exact block prefix optimum for one erasure per window

This extends the [single-window 13/8 result](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) and Nemenyi's product-clique bound. Assume independent uniform switch words, at most one announced phase erasure in each window, and one separately trusted binary prefix packet.

**Type is already in the surviving reports.** From [Euler's edge classification](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md), the 32 words with bit 1 set and bit 5 clear (B) have no confusion edge to the other 96 (T). The outside masks preserve both marked bits, mask 2 acts only with bit 5 set, and masks 32 and 34 are exhausted by the triangle edges. B is two-colorable by the outside parity and has a perfect matching (flip bit 0). T is three-colorable by Euler's rule and partitions into triangles. The two types are distinguishable even with erasure.

For a fixed type pattern of m windows with a T's, the strong product partitions into 32^a 16^(m-a) cliques of size q_a=3^a 2^(m-a). Product coloring gives exactly q_a classes of equal size. Number the colors consecutively from 1, separately for each type pattern, then reuse those labels globally. The resulting weights are
```
W_j = sum_{a : q_a >= j} binom(m,a) 32^a 16^(m-a), j=1,...,3^m.
```
Any k color classes can cover at most min(k,q_a) words per clique in each type pattern. The reused labels saturate every such bound simultaneously, so W majorizes every feasible weight vector. Huffman coding W gives the exact minimum. For m=1,2,3 the respective rates are 13/8, 25/16, 595/384.
```python
from heapq import heapify, heappop, heappush
from math import comb
from fractions import Fraction
def rate(m):
    w=[0]*3**m
    for a in range(m+1):
        for j in range(3**a*2**(m-a)):
            w[j]+=comb(m,a)*32**a*16**(m-a)
    heapify(w)
    cost=0
    while len(w)>1:
        z=heappop(w)+heappop(w)
        cost+=z
        heappush(w,z)
    return Fraction(cost,m*128**m)
assert [rate(m) for m in (1,2,3)] == [Fraction(13,8),Fraction(25,16),Fraction(595,384)]
```

**Sharp asymptotics.** A, the number of T windows, is Bin(m,3/4). The label J conditional on A=a is uniform on [1,q_a]. Hence H(J|A)=m(1/4+(3/4)log2(3)). Let b(j)=max(0,ceil(log_{3/2}(j/2^m))). On [1,q_a], b(j)<=a, and conditional on A=a the probability of a-b(J)>=r is at most (2/3)^r, by counting labels through q_(a-r) (zero if a<r). Thus A-b(J) has bounded mean and bounded entropy, so H(A|J)=O(1). Stirling for the binomial gives H(A)=(1/2)log2(m)+O(1). The optimal prefix mean differs from H(J) by less than one, giving
```
m(1/4+(3/4)log2(3)) + (1/2)log2(m) + O(1).
```
The asymptotic rate is 1.4387218755 bits per window. The half-log term is the shared packet framing cost. This is the mixed-radix/guarded Ferrers distinction: the active arity is already known from data, and one label bank can be reused across shapes. The outside-bit matching is a cube direction (as in the Rule-90/tournament register), whereas the triangle carries a genuinely ternary read. In lattice gluing terms the type is a seam mark available on the observer's side. No claim is made that real prime windows have independent uniform words.
