# Extending the Gray-code cycle compiler beyond powers of two

The [directed spectrum compiler](https://github.com/eliottcassidy2000/math/blob/ecf0ce8b5d81fba7bc2dd97cb1b9bf73dbd27c3c/research/fermat-pollock-directed-cycle-spectrum-linear-coordinate-compiler.md) realizes one directed 2k-cycle using two one-hot shores, a reference coordinate, and one Boolean slack per forbidden rectangle. One rectangle with row set A and column set B adds the affine slack 1−1_A(x)−1_B(y): it is Boolean precisely outside A×B. Thus the best dimension *in this rectangle architecture* is 2k+1+r(k), where r(k) is the minimum number of all-nonedge rectangles covering the complement of the k×k cyclic two-diagonal board. This is Boolean rank of the complement adjacency, not the real rank of the edge-incidence matrix. The latter and the oriented circulation spectrum do not change with the rectangle cover.

## General bound

For even k≥4, r(k)≤2 ceil(log₂ k). In Q_d there is a simple cycle of each even length 4≤k≤2^d. Induct by retaining the lower half Q_(d−1) when possible. For k>2^(d−1), take a Hamilton cycle in the lower half and choose (k−2^(d−1))/2 pairwise disjoint edges along that cycle. Replace each chosen edge by the detour that moves up to the copied edge and back down. This preserves simplicity, adds two new vertices per edge, and there are enough disjoint edges. The d=2 base is a square.

Label the left shore by this k-cycle in Q_d in cyclic order. For every bit, use the same two forbidden rectangles as in the dyadic construction: reject left codes with a bit opposite to a shared bit of the two allowed neighbors of a right vertex. Those neighbors differ in one bit, so no other code passes all shared-bit tests. This proves the bound for every even k, with no padding of the intended directed cycle.

For odd k≥3, take a (k+1)-cycle in Q_ceil(log₂ k) and omit one vertex. All but one adjacent pair still differ in one coordinate. The shortcut endpoints differ in two coordinates, since two consecutive cube edges of a simple cycle cannot flip the same bit. Their shared-bit box contains four corners, of which one is the deleted vertex, so at most one nonedge survives. Add a single rectangle for that leftover entry. This gives r(k)≤2 ceil(log₂ k)+1. In both cases the resulting half-bank has first magnitude-balanced return exactly 2k, and all later positive lengths multiples of 2k, as in the original compiler.

## Exact small rectangle budgets

| k | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|
| r(k) | 3 | 4 | 5 | 5 | 6 | 6 |
| Total sign factors in this architecture | 10 | 13 | 16 | 18 | 21 | 23 |

The k=6 cover's row masks are 12,56,33,18,7 (bits 0 through 5). Each rectangle uses all columns j for which neither j nor j+1 mod k is in its row mask. Thus the first twelve-slot return uses 18 factors in this construction, rather than 19 with one slack per right site. This is not optimality among arbitrary sign banks; for example the four-slot parity tetrahedron is far cheaper than the k=2 version of an endpoint compiler.

The following exhaustive replay suffices for the exact lower bounds. Enumerate all nonempty proper row sets and make each choice maximal on the column side. Discard masks contained in another candidate after this enumeration. At each node an uncovered cell must lie in one of the selected rectangles; branch on those containing that cell. Subtract each selected rectangle from the uncovered universe. The first successful depth certifies the optimum.

```python
from functools import lru_cache
def optimal(k):
    cells = [(i,j) for j in range(k) for i in range(k)
             if i not in (j,(j+1)%k)]
    covers = set()
    for a in range(1,(1<<k)-1):
        covers.add(sum(1<<p for p,(i,j) in enumerate(cells)
                       if (a>>i)&1 and not ((a>>j)&1)
                       and not ((a>>((j+1)%k))&1)))
    covers = [v for v in covers if v and
              not any(v != w and (v&w)==v for w in covers)]
    by = [[v for v in covers if (v>>p)&1] for p in range(len(cells))]
    @lru_cache(None)
    def ok(left,h):
        if not left: return True
        if not h: return False
        weights = sorted(((left&v).bit_count() for v in covers), reverse=True)
        if sum(weights[:h]) < left.bit_count(): return False
        p = min((p for p in range(len(cells)) if (left>>p)&1),
                key=lambda p: len(by[p]))
        return any(ok(left&~v,h-1) for v in by[p])
    return next(h for h in range(1,k+1) if ok((1<<len(cells))-1,h))
assert [optimal(k) for k in range(3,9)] == [3,4,5,5,6,6]
```

An analytic restriction: the row masks of **rectangle memberships** form an antichain. Inclusion between two such membership sets would imply inclusion of their unions of covered columns, but the columns excluded by the two rows are distinct sets of the same size. Hence k≤binom(r(k),floor(r(k)/2)) by Sperner. The remaining gap is a geometric/Boolean covering problem, not a height estimate or Pollock representation result.
