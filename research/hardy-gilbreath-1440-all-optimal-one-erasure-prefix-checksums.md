# All average-optimal one-erasure prefix checksums for the 1440 witness

[Hadamard's 13/8-bit optimum](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) has a full equality classification. For the fixed literal prefix code {0,10,11}, there are **550,645,530,624** optimal maps from the 128 labeled switch words. Their class sizes are precisely (48,32+j,48−j), j=0,...,16, with the first coordinate assigned to the short codeword. The exhibited 48,48,32 majorizer is not forced at equality.

## Read the graph as two separate parts

Use the [successful phase vectors](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md) and [erasure graph](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md). The four roles inside each fixed-bit fiber are offsets 0, 32, 34 (triangle) and 2 (isolated). All edges between fibers preserve role. For masks 1,4,8,64 every role has the cross-fiber edge. For mask 16 the isolated role always has it; all three triangle roles have it precisely when base bit 0 is set. This checks all 392 edges by the saved phase-vector replay.

Thus the isolated roles form Q5. The triangle roles form the Cartesian product of K3 with a graph H: the two bit-16 layers are each Q4, and their cross-edges occur just where bit 0 is set. H is connected. In a ternary coloring, each triangle uses all colors. Across an edge of H, the relative permutation of the two triangles must be a derangement on three letters, hence a 3-cycle. Therefore every triangle has the same cyclic orientation. With either orientation chosen, its cyclic shift is precisely an arbitrary proper 3-coloring of H.

Each independent class has size at most 48 by the triangle and matching partition. Since three colors are needed, an optimal prefix code must have one length-one word. The mean is at least 2 minus the mass of that short word; equality at 13/8 requires 48 short-labeled inputs and every other input at length exactly two. Thus there are exactly three codewords. The short class contains one vertex from every triangle and 16 vertices from the isolated cube. A 16-set independent in Q5 must be one of its two parity shores: its incident edges already account for the entire regular graph, so its complement is independent too, and connectedness fixes the bipartition. The other 16 isolated vertices can be assigned either long color independently. Consequently the class sizes have the claimed form, and the count for literal codewords is 2·P_H(3)·2·2^16. Quotient by swapping just the two long labels if their names are irrelevant.

## Exact small replay

The value P_H(3)=2,100,546 can be computed from Q3 only. Split each of the two Q4 layers of H into its bit-0=1 and bit-0=0 cubes. The two bit-0=1 Q3 cubes must differ pointwise in color; each bit-0=0 Q3 cube need differ only from the corresponding bit-0=1 cube. If d(a) counts Q3 colorings pointwise different from a, then P_H(3)=Σ_(a,b pointwise different) d(a)d(b).

```python
from itertools import product
Q=[a for a in product(range(3),repeat=8)
   if all(a[i]!=a[i^j] for i in range(8) for j in (1,2,4))]
assert len(Q)==114
def dis(a,b):
    return all(x!=y for x,y in zip(a,b))
D=[sum(dis(a,b) for b in Q) for a in Q]
H=sum(D[i]*D[j] for i,a in enumerate(Q) for j,b in enumerate(Q) if dis(a,b))
assert H==2100546
assert 4*H*2**16==550645530624
```

This is a labeled checksum classification for one named witness, not a classification of prime blocks or a solution to the multi-window coding problem. It is the same distinction as the [labeled versus orbit-mass bank problem](https://github.com/eliottcassidy2000/math/blob/89b30a81e2351f9f02a585acd0776d1b57b2e411/research/hardy-two-hidden-pairs-dual-drops-third-type-at-26.md): an optimal weight bound need not dictate the smaller classes.
