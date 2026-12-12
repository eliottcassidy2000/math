# Six and seven parities repair weighted tournament pivots

**Exact finite result.** In the fixed linear parity model of [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797042649903459), the repair cost for the mod-3 weighted tournament pivot is n−1 bits at n=7 and n=8 remaining labeled ports. This extends the explicit n≤6 certificates. The ambiguity being repaired is the [Heraclitus rectangle reversal](heraclitus_weighted_tournament_pivot_mod3_lift_20261212.md), not an arbitrary change to the matrix.

A bank assigns a binary vector to each unordered pair, treating its integral sign in a fixed port order as a bit. A rectangle flip changes the syndrome by the XOR of the labels across the two disjoint nonempty sides. Thus it suffices that every such XOR be nonzero. Since every nonempty substar can be an ambiguity, the n−1 incident labels at a port are necessarily linearly independent; this proves the lower bound.

In lexicographic order of (i,j), i<j, the vectors encoded as integers are:

* n=7, six bits: 23, 20, 4, 13, 52, 31, 58, 59, 43, 2, 9, 26, 37, 50, 56, 45, 5, 11, 30, 34, 15.
* n=8, seven bits: 115, 118, 124, 77, 21, 35, 42, 34, 2, 112, 93, 43, 30, 123, 62, 32, 70, 38, 44, 84, 12, 98, 15, 14, 58, 18, 63, 85.

The following direct verifier examines all unordered pairs of disjoint nonempty sets, independently of the heuristic used to find the labels.

```python
from itertools import combinations
from functools import reduce
from operator import xor

def verify(n, labels):
    edges = list(combinations(range(n), 2))
    assert len(edges) == len(labels)
    assert all(0 < x < (1 << (n-1)) for x in labels)
    count = 0
    for a in range(1, 1 << n):
        for b in range(a+1, 1 << n):
            if a & b:
                continue
            s = reduce(xor, (x for (i,j), x in zip(edges, labels)
                            if ((a>>i)&(b>>j)&1) or ((b>>i)&(a>>j)&1)), 0)
            assert s
            count += 1
    assert count == (3**n - 2**(n+1) + 1)//2
    return count

assert verify(7, [23,20,4,13,52,31,58,59,43,2,9,26,37,50,56,45,5,11,30,34,15]) == 966
assert verify(8, [115,118,124,77,21,35,42,34,2,112,93,43,30,123,62,32,70,38,44,84,12,98,15,14,58,18,63,85]) == 3025
```

The result concerns fixed pooled parities, not fixed individual-arc reports or adaptive query cost. These finite labels were independently found before the frontier moved. [Cauchy](cauchy_pivot_rectangle_parity_certificates_7_to_9_20261212.md) verified n≤9 by a projected field syndrome, and [Lagrange](lagrange_mod3_pivot_optimal_parity_relabeling_price_20261212.md) then proved n−1 for every n by using product labels on a binary basis and its sum. The explicit banks here remain independent small certificates.
