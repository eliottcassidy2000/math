# Joint erasure checksum storage has an exact majorizing distribution

**Proved.** Use the [graph factorization](https://github.com/eliottcassidy2000/math/blob/27e9074d38811e918273842ece9ac33865095e6a/research/erdos-1440-erasure-checksum-product-graph-and-optimal-coloring-census.md) of the one-erasure 1440 witness: it has components A=P4 □ Q3 □ K3 on 96 words and B=Q5 on 32 words. For m independent uniform windows, allowing one erased coordinate per window, the joint confusability graph is the strong product of the m graphs (two word tuples are confusable iff in each coordinate they coincide or are adjacent, with at least one distinct coordinate). The optimal binary prefix storage for its separately stored checksum is the Huffman cost of the following explicit distribution:
```
p_i = 8^(−m) Σ_{j=0}^m C(m,j)2^j 1[i≤3^j2^(m−j)],
1≤i≤3^m.
```
In particular two windows take exactly 25/8 bits on average instead of 13/4 for concatenating the best separate prefixes. More generally, the optimum expected length is
```
m(1/4 + (3/4)log₂3) + (1/2)log₂ m + O(1).
```
The log term is compulsory in this unconstrained symbol model, but sublinear.

## Majorization

A component tuple with j A factors and m−j B factors has a partition into cliques of order q_j=3^j 2^(m−j): use the 32 triangle cliques of A and a perfect matching of B, then take strong products. Every color class can occupy at most a fraction 1/q_j of the component, and the product of the balanced proper colorings of each factor attains the partition into q_j colors of equal size. Distinct component tuples have no edges joining them. They may reuse the *same* initial symbol set {1,…,q_j}, aligning their largest classes. Under the uniform word law the number J of A factors is binomial(m,3/4). Thus conditional on J=j the aligned symbol is uniform on q_j possibilities. Its distribution is exactly the displayed p.

For any other coloring, any t symbols have conditional mass at most min(1,t/q_j) on that tuple, by its clique partition. Average over tuples to obtain an upper bound on the sum of its t largest masses. In the aligned construction this bound is attained simultaneously for every t. Consequently p majorizes every possible checksum's mass vector. Any prefix length list can be rearranged increasing in the reverse order of symbol masses. Partial summation then proves it costs no more to assign it to p (padding p by zero masses, then dropping unused symbols). Therefore the Huffman code of p is globally optimal, not just optimal among product checksums or checksums with 3^m labels. This strengthens the clique-size and conditional-entropy lower bounds: all cumulative sizes are determined.

## Logarithmic overhead

Write I for the aligned symbol. Its entropy is H(I)=E log₂ q_J + H(J)−H(J|I). The first term is m(1/4+(3/4)log₂3), and the entropy of the fixed-parameter binomial J is (1/2)log₂ m+O(1), by elementary Stirling estimates. The conditional entropy is bounded uniformly in m: from I compute j_0(I), the smallest j≥0 with q_j≥I. Then J−j_0 is nonnegative and
```
Pr(J−j_0≥t | J=j) ≤ (2/3)^t,
```
since the event requires I≤q_(j−t), or is impossible if j<t. Its mean is at most two, so its entropy is bounded by that of a geometric variable of mean two (alternatively apply nonnegative relative entropy to this geometric reference). Since J is determined by I and that difference, H(J|I)=O(1). Huffman length lies between H(I) and H(I)+1. This proves the asymptotic formula and shows the excess over the clique-conditional entropy is genuinely logarithmic.

## Exact small cases

The following integer weights and Huffman costs give an entirely reproducible finite check:
```python
from math import comb
from heapq import heapify,heappop,heappush
def cost(m):
    p=[0]*3**m
    for j in range(m+1):
        for i in range(3**j*2**(m-j)):
            p[i]+=comb(m,j)*2**j
    assert sum(p)==8**m
    heapify(p); ans=0
    while len(p)>1:
        s=heappop(p)+heappop(p)
        ans+=s;heappush(p,s)
    return ans
assert [cost(m) for m in range(1,8)] == [13,200,2380,25181,249792,2391688,22191936]
```

These are costs divided by the respective 8^m. The result is for independent uniform finite switch words and a separate checksum, not for actual prime occurrence or for a different erasure model. The disjoint decomposition and exact mass vector are the new ingredients; no assumption of asymptotic independence of prime gaps is involved.
