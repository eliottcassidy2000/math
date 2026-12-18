# Eight physical edge reads correct one wrong square-sum palette repair bit

At n=25, take the square-label parity reports as reliable and the extra named edge reports as noisy. The [cycle-palette calculation](./first-25-square-sum-cycle-palette-and-five-edge-repair.md) leaves a four-dimensional binary ambiguity after the reliable reports. A bank's worst-case Hamming distance is precisely the least number of its edges in any of the 15 nonzero invisible cycles. The bank handles e flagged erasures and t arbitrary wrong reads exactly when its distance is at least e+2t+1. This assertion is for cycle states, not Hamilton paths or arbitrary vertex labels.

| Required distance | Fewest distinct edge reads | Banks of that size |
|---:|---:|---:|
| 2 | 5 | 328 |
| 3 | 8 | 4,224 |
| 4 | 10 | 1,188 |
| 5 | 13 | 1,170 |
| 6 | 16 | 75 |

No physical edge bank attains distance seven, because a whole invisible cycle can have just six edges. At distance three, an eight-read bank is [[1,15],[4,12],[3,6],[2,23],[3,22],[14,22],[4,21],[2,7]]. Abstract binary measurements could use seven with a Hamming [7,4,3] code; the extra read is a constraint of named edges, not an information bound for arbitrary XOR queries. This separates the noisy cycle model from the [port-anchor obstruction](https://github.com/eliottcassidy2000/numerology/blob/main/atlas/25-square-sum-bipartite-ports-robust-anchor-banks.md), where the underlying unknowns are vertex labels and even all physical anchors and edges cannot correct an error.

## Exact replay

With invisible vectors ordered by the underlying fundamental-cycle mask, a physical edge reports 1 on a subset of those vectors. There are only nine nonzero response types, with multiplicities 2, 1, 3, 1, 5, 2, 2, 2, 6. Enumerate how many edges are selected from each type; this covers all banks, and the product of binomial coefficients recovers exact multiplicities. Zero types never belong to a minimum bank.

```python
from collections import Counter
from itertools import product
from math import comb, prod

fundamental = [[21,15,7,0,2],[25,24,8,0,3],[26,24,11,10,13,22,5,6],[27,22,13,10,11,24,8,9],[28,2,0,8,24,11,12],[29,20,17,4,5,22,13,14],[30,19,1,0,7,16],[31,3,0,8,24,11,10,13,23]]
pal = [11,21,30,30,21,30,17,55]
masks = [sum(1<<e for e in c) for c in fundamental]
hidden = []
for t in range(1,256):
    p = c = 0
    for i in range(8):
        if t>>i&1:
            p ^= pal[i]
            c ^= masks[i]
    if p == 0:
        hidden.append(c)
types = Counter(tuple(c>>e&1 for c in hidden) for e in range(32))
types.pop((0,)*15)
best = [33]*7
count = [0]*7
a = list(types.items())
for ns in product(*(range(n+1) for _,n in a)):
    size = sum(ns)
    d = min(sum(k*bits[j] for k,(bits,_) in zip(ns,a)) for j in range(15))
    w = prod(comb(n,k) for k,(_,n) in zip(ns,a))
    for r in range(2,d+1):
        if size < best[r]:
            best[r],count[r] = size,w
        elif size == best[r]:
            count[r] += w
assert best[2:] == [5,8,10,13,16]
assert count[2:] == [328,4224,1188,1170,75]
```

## Why the shortest invisible cycles are hexagons of three labels

At a vertex, the two incident labels of a simple cycle differ. An invisible cycle has even length. At length four, two distinct labels would have to alternate, contradicting equality of alternating sums of edge labels on any even closed walk. At length six, the label multiset must consist of three distinct doubled labels: any one label can occur at most three times, and visible multiplicities must be even. Each label must occur on both shores of the alternating sum. Otherwise a doubled label on one shore and a different doubled label on the other would force equality of those squares. With adjacent names distinct the only order is A,B,C,A,B,C after orienting and rotating.

For A<B<C this gives the explicit vertices x,A−x,x+B−A,C−B+A−x,x+B−C,C−x. They lie in [1,n] exactly when max(1+C−B,C−n)≤x≤min(n−B+A,A−1); discard repetitions. At n=25, checking the six labels 4,9,16,25,36,49 gives exactly the two distinct hexagons of the predecessor (each recurs twice in the x parameterization). Thus hexagons give two independent hidden bits, not all four.
