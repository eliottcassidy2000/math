# Every positive correction fits five distinct tetrahedral slots

The [four-slot cap table](https://github.com/eliottcassidy2000/math/blob/50917599c9ac7f0ae05f9749fb0de88893e32201/research/weil-pollock-odd-exchanges-exact-index-cap-table.md) and [common-axis obstruction](https://github.com/eliottcassidy2000/math/blob/6c98d74602dc1513f7d8cb3cda3d44d9447ddaa5/research/lagrange-pollock-odd-common-axis-spectrum-and-unit-cap.md) leave many odd corrections unclassified with four slots. With five slots, **every positive integer** is a tetrahedral difference between distinct positive-index tuples having the same sum and square sum. The octahedral spectrum in this model is therefore exactly the positive multiples of four. For a unit tetrahedral correction, the smallest five-slot index cap is **21**, down from 271 with four slots.

## Two affine strips for the odd sector

Let t be positive and even, and L be odd. Form two signed integer lists, before their common translation:
```
U = (L+4, t+1, 1−t, L,   1)
V = (L+3, t,   −t,  L+1, 3).
```
Their first sums agree. The difference of their square sums is 6+2−8=0 by grouping the two L entries, the two t entries, and the constant. Their signed tetrahedral difference is exactly
```
Σ T(U) − Σ T(V) = 3L+t²+2.
```
Indeed the cubic difference is (18L+36)+6t²+2−26, and T(n)=(n³+3n²+2n)/6. A common translation preserves all three statements, so the signed intermediate indices are just an algebraic convenience, not summands.

For odd target m choose d=m unless m≡1 mod 6, in which case take d=−m and reverse the final exchange. Then d≡3 or 5 mod 6. Choose t in {2,8} if d≡3, and in {6,12} if d≡5, and put L=(d−t²−2)/3, which is odd. The complete forbidden L set for distinctness in either list is
```
{t+1, 1−t, 1, t−3, −t−3, −3, t−1, −t−1}.
```
This comes from equating an L entry with a constant or t entry; within each of those two groups the entries are already distinct for t even ≥2. Thus the excluded signed d values for the four choices of t are
```
 2:  −9, −3, 3, 9, 15
 8:  33, 39, 45, 57, 69, 81, 87, 93
 6:  11, 17, 23, 29, 41, 47, 53, 59
12: 101,107,113,137,149,173,179,185
```
Within either row-pair the exception sets are disjoint. Therefore some allowed t always works. Translate both lists by 1 minus their common minimum. This keeps t≤12 and gives the simple uniform index cap m/3+66: the total span is max(L+4,t+1)−min(L,−t) and |L|≤(m+t²+2)/3. The even sector uses [Hadamard's four-slot constructions](https://github.com/eliottcassidy2000/math/blob/40470bfa6e934a54a739118b31ac0e960044b7b4/research/hadamard-pollock-four-slot-even-spectrum-and-parity-law.md) plus one common unused positive index. Octahedral differences follow from O(n)=4T(n)−2n²−n; it is also the necessity of four-divisibility.

In midpoint terms, the displacement is (1,1,1,−1,−2) in doubled coordinates, and sliding L moves the first and fourth centers together. These opposite displacement signs make the square-moment change under the slide exactly zero, leaving an affine cubic correction. This contrasts with [the all-odd, fixed-displacement four-slot anisotropy](https://github.com/eliottcassidy2000/math/blob/d42801c23d2c8d75e544ccf93827af7eebe4a200/research/hadamard-pollock-all-odd-displacement-anisotropic-at-two.md), where the quadratic term cannot vanish on a nonzero line.

## Sharp unit cap

For m=1, take d=−1 and t=6, giving L=−13 and, after translation, (1,5,9,15,21) and (2,4,8,17,20). Their common lower moments are 51 and 773; their tetrahedral totals differ by one. The exhaustive test below has 15,504 subsets at cap 20, with no unit pair. At 21 there are exactly two pairs; the other is (1,7,13,17,21) versus (2,5,14,18,20).

```python
from itertools import combinations
from collections import defaultdict
def unit_pairs(N):
    groups = defaultdict(lambda: defaultdict(list))
    out = set()
    for a in combinations(range(1,N+1),5):
        k = (sum(a),sum(x*x for x in a))
        t = sum(x*(x+1)*(x+2)//6 for x in a)
        g = groups[k]
        for b in g[t-1]+g[t+1]:
            out.add(tuple(sorted((a,b))))
        g[t].append(a)
    return out
assert not unit_pairs(20)
assert unit_pairs(21)=={
    ((1,5,9,15,21),(2,4,8,17,20)),
    ((1,7,13,17,21),(2,5,14,18,20)),
}
```
This closes the **five-slot exchange magnitude** problem, not Pollock's five-tetrahedral or seven-octahedral representations. In particular, the common lower moments here vary with the desired adjustment; an arbitrary target does not supply either endpoint of a needed exchange.
