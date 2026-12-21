# A known erasure in the two Petersen slab readout models

A query that is marked missing is not a possibly wrong bit. Keep the two readout models separate.

## Physical edge bank: arbitrary even numbers of names

Use the [slab two-name query reduction](https://github.com/eliottcassidy2000/math/blob/15563c61621681bf9fef19a080f53341586d5ec4/research/littlewood-hypersimplex-all-size-local-edge-one-lie-budget.md). There are n even names, n≥6, and a question asks whether the name is one of two specified names. With at most one known erasure, the exact unsigned fixed budget is ceil(3n/4). If the answer bits may all have been inverted, the budget is the same except at six and eight names, where it is six and seven respectively. The calibration bit need not be an actual triangle-register reversal.

For a query multigraph the distance for names i,j is d_i+d_j−2m_ij. With m queries, unsigned decoding requires distances at least two; signed decoding additionally requires at most m−2. An isolated name forces everyone else to have degree two or more, costing at least n−1 queries. Otherwise write x,z,y for the numbers of degree-one, degree-two, and degree-three-or-higher names. Every degree-one name attaches to a high-degree name: a degree-two or degree-one neighbor gives distance at most one. Hence the high degree sum H is at least both x and 3y. Averaging the two bounds gives x+2z+H≥3n/2. Equality without an isolate requires z=0, x=3y, and every high-degree name to have degree three, with all stubs spent on leaves.

For the upper bound, use disjoint four-vertex stars; for n≡2 mod 4 replace one by a six-vertex star. The distances are at least two. For n≡0 mod 4 and n≥12 the greatest distance is six, at most m−2. For n≡2 mod 4 and n≥14 the greatest is eight, also at most m−2. At n=10, take two adjacent degree-three hubs each with two leaves, and a separate four-vertex star; m=8 and every distance lies in [2,6]. At n=8, six queries force two disjoint four-vertex stars by equality and thus have hub distance six, too large. A four-vertex star plus a four-cycle works with seven queries. At n=6, a six-cycle works; the five-query exclusion is [in the original tiling refinement note](https://github.com/eliottcassidy2000/math/blob/e6256fc868aeb60776a0b7850d3f8693552242d9/research/weil-petersen-slab-sharp-tournament-tiling-symmetry.md). Every construction uses distinct unordered pairs, so the multiple physical copies are not needed.

## Relative gauge signs: twelve gauges, nine coordinates

On [Shannon's named relative gauge sign code](https://github.com/eliottcassidy2000/math/blob/a04a0bdd8c8f0fe560151437249d77bbb8bb6a0f/research/shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md), the sharp erasure budgets are **6 fixed, 5 adaptive**. Exactly twelve fixed banks of six sites work: omit a complete rook row, a complete rook column, or a permutation diagonal. A bank omitting three sites fails precisely when the triple is contained in one of the eighteen distance-four supports; these are the old nine rectangles and nine open crosses. Among three rook cells, the forbidden shapes are the L and the shape with two cells in a common row and the third in the unused column (and its transpose). An L sits in a rectangle. The second shape sits in the open cross at the intersection of the repeated row and the third cell's column. Every four-cell omission contains a forbidden triple: two triples in any such four-set share two cells, whereas a pair from a line extends to at most one line/permutation diagonal of the allowed types, and a pair across rows/columns extends to at most one permutation diagonal. This proves the fixed lower bound without bank search.

For feedback, force the first query erased. Then four total queries would leave at most eight binary words, too few. The adaptive upper bound allows the erased reply as a third branch while it is still available. This is the erasure counterpart of [Euler's one-lie strategy](https://github.com/eliottcassidy2000/math/blob/644ea75b4c90a2847326e0f6f1103e9ce3aea19d/research/euler-petersen-adaptive-regular-gauge-reads.md). Exact replay in Python:

```python
from functools import cache
from itertools import combinations
W=[0,110,117,158,179,201,285,299,338,420,455,504]
P=[sum((w>>i&1)<<j for j,w in enumerate(W)) for i in range(9)]
ds=[a^b for a,b in combinations(W,2)]
masks=[m for m in range(512) if all((d&m).bit_count()>=2 for d in ds)]
assert min(m.bit_count() for m in masks)==6
assert sum(m.bit_count()==6 for m in masks)==12
@cache
def win(M,A,e,d):
    if A.bit_count()<=1: return True
    if d<=e or A.bit_count()>2**(d-e): return False
    for i,p in enumerate(P):
        if M>>i&1:
            N=M^(1<<i)
            if win(N,A&p,e,d-1) and win(N,A&~p,e,d-1) and (not e or win(N,A,0,d-1)):
                return True
    return False
assert not win(511,4095,1,4)
assert win(511,4095,1,5)
```

The fixed cap of 6 here and the physical bank of 6 at n=6 with calibration are distinct. [The mixed edge/triangle error budget](https://github.com/eliottcassidy2000/math/blob/3f915ebf44c0aaa0ce05ce363731233c808ed552/research/riemann-petersen-slab-joint-edge-triangle-error-budget.md) has neither naming assumption: these read counts should not be substituted into that distance theorem. The rook proof explains the omission pattern given a named chart, not how to infer the chart from actual prime gaps.
