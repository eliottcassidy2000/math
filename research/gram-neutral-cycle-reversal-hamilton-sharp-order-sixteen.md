# A named-Gram-neutral single cycle flip first changes H at order 16

**Proved.** Among all directed simple-cycle reversals preserving the full named skew Gram of a tournament, the smallest order permitting a change of Hamilton-path count is 16. This uses the exact admissible-cycle classification in [Opus's Gram-neutral flip theorem](https://github.com/eliottcassidy2000/each-problem/commit/d7e9cc28f57d4baa0f9f447f5025b6bb4b4d924d).

## Why the first three carriers tie

The admissible triangle is a module, and its flip is a relabeling fixing all outside vertices. For a cycle of admissible even length 2k take shores A_i=2i and B_j=2j+1, indices mod k. The alternating chord formula makes each shore invariant under cyclic translations separately. The A-to-B steps are a circulant set D of offsets j−i. Reflection i↦−i on the original cycle carries offsets j−i to −1−(j−i); all noncycle cross chords are fixed by this reflection rule on differences. It interchanges offset 0 and −1, exactly the two nearest-neighbor cycle families. Hence the flipped cross-step set is D' = −1−D. When k=3 or 5, either D or its complement has at most two elements. A set of at most two points in a cyclic group and its reflection are translates (for a pair use their sum as the translation from the negated pair). The same statement therefore holds for D itself. Translating one shore and fixing the other realizes the flip up to isomorphism; every outside contact is parity-constant, so the same isomorphism fixes the exterior pointwise. This is unconditional, not a finite-scan claim.

The next carrier has k=7. On the core alone the flip is converse followed by shifting the cycle labels by one: the shift negates unchanged chords and keeps the directed cycle matrix. This preserves H. With one outside vertex there are two cases. A vertex with a constant orientation to the whole core is a source or sink, so H is the bare core count. A vertex with opposite contacts to the two shores is fixed by the operation of taking the converse and shifting the core by one, because these operations reverse its contact signs twice. Thus no counterexample has order at most 15.

## Exact order-16 witness

In the following masks bit j represents i→j in row i:
```
[23818,34284,29737,38832,20647,40641,17053,47877,19060,44055,27088,45150,26434,33147,10922,21845]
```
On vertices 0 through 13 flip the directed cyclic order 0→1→⋯→13→0. Outside vertex 14 beats odd core vertices only. Outside vertex 15 beats even core vertices and vertex 14. Both boards are strongly connected because the core has a spanning directed cycle in each orientation and each outside vertex has arcs in and out of the core. Here D={0,1,5}, D'={1,5,6}; the first has cyclic gap word (1,4,2), the second (4,1,2), not a cyclic shift. Named Gram equality also follows by direct entrywise dot products.

The four first-vertex counts (an even core vertex, an odd core vertex, 14, 15) are:
```
before  88130300  99038086  83612354  105471681
after   88144220  99011959  83570788  105501788
```
Core counts repeat seven times on each shore. The totals are 1,499,262,737 and 1,499,165,829; the flip lowers H by 96,908.

Exact independent replays used forward subset counts and a memoized first-vertex recurrence. A standalone Python replay:
```python
from functools import cache
R = [23818,34284,29737,38832,20647,40641,17053,47877,19060,44055,27088,45150,26434,33147,10922,21845]
T = [row ^ (1 << ((i+1)%14)) ^ (1 << ((i-1)%14)) if i<14 else row
     for i,row in enumerate(R)]
n = len(R)
def gram(rows):
    for i in range(n):
        assert not (rows[i] >> i & 1)
        for j in range(i):
            assert (rows[i] >> j & 1) + (rows[j] >> i & 1) == 1
    S = [[0 if i==j else 2*(rows[i]>>j&1)-1 for j in range(n)]
         for i in range(n)]
    return [[sum(x*y for x,y in zip(a,b)) for b in S] for a in S]
def counts(rows):
    @cache
    def paths(i, unused):
        if not unused:
            return 1
        candidates = unused & rows[i]
        total = 0
        while candidates:
            b = candidates & -candidates
            candidates ^= b
            total += paths(b.bit_length()-1, unused ^ b)
        return total
    return tuple(paths(i, ((1<<n)-1) ^ (1<<i)) for i in range(n))
assert gram(R) == gram(T)
assert tuple(sum(counts(rows)) for rows in (R,T)) == (1499262737,1499165829)
```

## Three archive lenses

* [Two inflated shores](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/research/lagrange-two-inflated-shores-nonscalar-hamilton-transfer.md) explains why resolving only a scalar alternating statistic loses a port. Here an entire two-shore relabeling, not scalar cancellation, handles lengths six and ten.
* [Physical Gram forests](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/session197/path-polynomials/GRAM_FOREST_README.md) uses a different Gram, on path-cover coordinates, and points out that converse symmetry depends on the exterior. Here the named skew Gram is equal without an exterior symmetry.
* [Marked block-swap probe](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/05-knowledge/results/h17_exact_repairs_20261112/ports/mixed_probe.py) reads endpoint counts instead of a scalar; the first-vertex table above shows both shore contributions separately.
