# The exact joint prefix optimum for Gilbreath's one-erasure phase windows

This extends [the single-window 13/8 result](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) and the triangle/isolated-label matching product. For m independent windows with at most one announced erased phase **in each window**, a separately reliable binary prefix checksum can be stored jointly. Under uniformly random words, the exact mean is the Huffman cost of the following nonincreasing class masses:
```
W_j = sum over s with 2^(m-s)*3^s >= j of binom(m,s)*32^s*16^(m-s)
j = 1,...,3^m; divide all masses by 128^m.
```
This vector simultaneously maximizes every partial sum among all proper colorings, not just the largest class or alphabet minimum. The exact first four means are 13/8, 25/8, 595/128, and 25181/4096 bits. In particular two windows can use 25/8 on average, saving 1/8 bit from two independently prefix-coded checksums. In general the mean is
```
m*(1/4 + (3/4)*log2(3)) + (1/2)*log2(m) + O(1).
```
The finite model neither asserts consecutive-prime realization nor repairs an erroneous checksum.

## The component profile matters

In the [erasure graph](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md), fixing all but bits 1 and 5 gives one triangle and one isolated label in that fiber. Globally the triangles stay on their own shore T (96 words) and the isolated labels stay on I (32 words): the masks changing the fiber either preserve both these bits or change them only within a triangle. T partitions into 32 triangles and has a proper 3-coloring with three classes of size 32 (each triangle carries each color). I is bipartite by parity of the five remaining bits and the full bit-0 matching partitions it into 16 edges. Thus I has two classes of size 16.

The joint confusability graph is the strong product: distinct tuples can share a report after separate erasures exactly when in each coordinate their words agree or are adjacent. Its shores are indexed by T/I choices. A shore with s T coordinates has a clique partition into cliques of common size h_s=3^s*2^(m-s); its product coloring has h_s classes, with one vertex of each class per clique. There are no inter-shore edges. Name the product colors in each shore from 1 to h_s, aligning the names across all shores. This gives W. Conversely any k classes use at most min(k,h_s) vertices per clique on each shore, so they cannot exceed the first k masses of W. Reassign the largest masses to the shortest lengths in any alternative prefix code; summation by parts shows replacing its masses by W cannot increase cost. Drop unused codewords. Huffman therefore obtains the unrestricted optimum on W.

## Why the conditional-entropy gap is logarithmic

Let S count T coordinates, so S is binomial (m,3/4), and conditional on S=s the aligned class J is uniform on [1,h_s]. Thus H(J|S)=m*(1/4+(3/4)*log2(3)). Define K(J) as the least s with h_s>=J. One has S>=K. For every d>=1,
```
P(S-K >= d | S=s) <= (2/3)^d,
```
because when s>=d the event is J<=h_(s-d), and otherwise empty. Thus D=S-K has mean at most 2; its entropy is uniformly bounded by the entropy of the geometric law of that mean (or apply the relative-entropy inequality against that geometric law). Since K is known from J, H(S|J)=H(D|J)<=H(D)=O(1). The binomial entropy is (1/2)log2(m)+O(1), by Stirling's formula, and a binary optimal prefix adds less than one bit to entropy. This explains both why the conditioning lower bound gets the limiting rate and why it misses an unbounded additive term. For two windows the unnormalized mass profile is four 2304s, two 2048s, and three 1024s.

## Exact integer replay

```python
from math import comb
from heapq import heapify, heappop, heappush
from fractions import Fraction
def optimum(m):
    a=[sum(comb(m,s)*32**s*16**(m-s)
           for s in range(m+1) if j<=3**s*2**(m-s))
       for j in range(1,3**m+1)]
    assert sum(a)==128**m
    heapify(a)
    cost=0
    while len(a)>1:
        x=heappop(a)+heappop(a)
        cost+=x
        heappush(a,x)
    return Fraction(cost,128**m)
assert [optimum(m) for m in range(1,5)]==list(map(Fraction,
    ['13/8','25/8','595/128','25181/4096']))
```
