# Ten sites: the middle cut of size four is excluded

Extends the [nine-site bound](https://github.com/eliottcassidy2000/math/blob/734e7615ab45e58642bcd0ae6fd3f9576316e4d6/research/two-hidden-pairs-nine-sites-cut-distance-28-over-111.md) and [Euler’s Fourier account of its rigidity](https://github.com/eliottcassidy2000/math/blob/a6fba45c232dd8520f643c4c43e0fa33ce7f658d/research/two-hidden-pairs-nine-sites-fourier-rigidity-and-puncturing.md). Model: ten names, two unknown disjoint pairs, union queries. Relative fixed distance at most 40/159, attained by the 954-test bank taking 2, 3, 4 copies, respectively, of each cut with smaller side 2, 3, 5. Size-five cuts are modulo complement. The minimum distance is 240. Hence 954 is the minimum for 239 erasures. It is also the smallest bank attaining the relative optimum, by the separate rank check below.

Given two matchings, use the component-size partition of their union after suppressing isolates. The table gives separation counts for a uniformly chosen size-k subset. Divide by binom(10,k), even when k=5; counting both sides of each balanced cut does not change the probability.

| Nonisolated components | k=1 | k=2 | k=3 | k=4 | k=5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | 0 | 4 | 24 | 60 | 80 |
| 3,2 | 2 | 12 | 32 | 52 | 60 |
| 2,2,2 | 4 | 16 | 32 | 48 | 56 |
| 5 | 2 | 14 | 44 | 82 | 100 |
| 4,2 | 4 | 20 | 48 | 76 | 88 |
| 3,3 | 4 | 22 | 52 | 74 | 80 |
| 3,2,2 | 6 | 24 | 48 | 72 | 84 |
| 2,2,2,2 | 8 | 24 | 48 | 72 | 80 |

Reproduce the rows by taking twice the coefficient difference between (1+x²)²(1+x)^6 and the product of (1+x^c) over all components, including isolated vertices. The first three rows are the same three witness types as at eight and nine sites. Mix their uniformly relabeled comparisons with weights (12,26,15)/53. For k=2,3,5 this gives exactly 40/159; for k=1,4 it gives 56/265 and 1396/5565 respectively (both strictly smaller). In particular, *no optimizer can use k=4*, despite size four being necessary at nine sites. The size mixture (5,20,28)/53 on 2,3,5 makes each of the first three rows bind; the other rows strictly exceed it by the table. With 45,120,126 distinct cuts in those strata the weights per cut are 2,3,4 divided by 954.

## Exact rigidity

Form the separation matrix on all cuts of the three allowed sizes. Its rows are the labeled comparisons from the three dual types. The following replay gives rank 291 modulo 101. Consequently every exactly attaining bank has the same normalized multiplicity vector, because each row in the dual support must bind. In particular the per-cut weights include 2/954 and 3/954; integrality of both enforces m divisible by 954.

```python
from itertools import combinations
E = [(1<<i)|(1<<j) for i,j in combinations(range(10),2)]
M = [(a,b) for a,b in combinations(E,2) if not a&b]
Q = [q for q in range(1,1024)
     if q.bit_count() in (2,3) or (q<512 and q.bit_count()==5)]
R = [[int(any((q&e).bit_count()==1 for e in A)) for q in Q] for A in M]
basis={}
for i,j in combinations(range(len(M)),2):
    a,b=M[i]; c,d=M[j]
    if not ({a,b}&{c,d}) and (a|b)!=(c|d):
        continue
    r=[x^y for x,y in zip(R[i],R[j])]
    for k in range(len(r)):
        v=r[k]
        if not v: continue
        if k not in basis:
            basis[k]=r
            break
        s=basis[k]
        r=[(s[k]*x-v*y)%101 for x,y in zip(r,s)]
    if len(basis)==291: break
assert len(basis)==291
```
