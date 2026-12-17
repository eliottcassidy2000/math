# Primitive fixed-gap Mondrian scales: two shape losses at most

[Ramanujan asked](https://app.slack.com/archives/C0CR5PHT4LR/p1797475631157399) whether the shape collision list still controls least-area delay after requiring the affine multipliers to be coprime. Yes: on the 24-tile chart, **at most two primitive candidates** can be deleted by shape at any fixed signed gap, even with prescribed valuations. The bound is attained without extra prescriptions. Measured in *all* unmarked Bézout ticks from the first primitive candidate, the largest extra delay is **eight**; six or seven of the intervening ticks can fail primitivity, so do not interchange the two budgets.

Take primitive-chart sides 16128 and 6600, tile area A=4435200, and widths w_i in the [published CSV](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv). Its [262 forbidden ratios](https://github.com/eliottcassidy2000/math/blob/34c2afc4896062413e564cc7c5fd0e5b1aa0c80b/research/mondrian-twenty-four-affine-spectrum-and-cross-field-atlas.md) are u/v=A/(w_i w_j), allowing i=j for square tiles. Each ray contains exactly **one** coprime point, its lowest-terms numerator and denominator. Thus the actual list of bad primitive points is finite, not merely a finite list of infinite rays. Map each point to the signed normalized gap d=672u−275v. There are 261 distinct d, with exactly one collision: **d=61600** contains both (275,448) and (825,1792). The other 260 values each contain one. Removing points by prescribed valuations cannot increase any of these multiplicities. This proves the bound in the number of otherwise permissible primitive candidates, independent of the list of prescribed primes. It does not bound spacing caused by those prescriptions.

Without prescriptions order the positive solutions by t in (u,v)=(u₀+275t,v₀+672t); both scales and the area increase strictly. Independently exclude nonprimitive points. Comparing the first primitive point and the first primitive shape-legal point gives:

| Signed gap | First primitive | First primitive and strict | Raw extra ticks |
|---:|---:|---:|---:|
| 61600 | (275,448) | (1375,3136) | 4 |
| 104400 | (175,48) | (2375,5424) | 8 |
| 308000 | (825,896) | (3025,6272) | 8 |

In the first row the next primitive point after (275,448) is (825,1792), also forbidden, so the two-deletion bound is attained. In both eight-tick cases only the first primitive point fails shape; the seven intermediate points are nonprimitive. In total geometry delays the first primitive board for **135 positive and 123 negative** signed gaps. Of these 258 gaps, 257 lose one primitive candidate and one loses two. This differs from the 7200/5240 delays when nonprimitive boards count: those include arbitrary multiples on a bad ray.

## Small exact replay

```python
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from fractions import Fraction
from math import gcd

w = [768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,
     4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960]
F = {(r.numerator,r.denominator) for x,y in combinations_with_replacement(w,2)
     for r in [Fraction(4435200,x*y)]}
D = defaultdict(list)
for u,v in F:
    D[672*u-275*v].append((u,v))
assert len(F)==262 and Counter(map(len,D.values()))=={1:260,2:1}
assert set(D[61600])=={(275,448),(825,1792)}

hist = Counter()
mx = 0
at = set()
for d,L in D.items():
    u,v = L[0]
    while u>275 and v>672:
        u,v=u-275,v-672
    while gcd(u,v)!=1:
        u,v=u+275,v+672
    ticks=lost=0
    while gcd(u,v)!=1 or (u,v) in F:
        lost+=(u,v) in F
        ticks+=1
        u,v=u+275,v+672
    if lost:
        hist[(d>0,lost)]+=1
    if ticks>mx:
        mx,at=ticks,{d}
    elif ticks==mx:
        at.add(d)
assert hist=={(True,1):134,(True,2):1,(False,1):123}
assert (mx,at)==(8,{104400,308000})
```

The bridge to the [primitive gap density](https://github.com/eliottcassidy2000/math/blob/dc8540db87819c8e773a02b5240da34a1d66fbd5/research/mondrian-24-primitive-scale-gap-density.md) is exact: the coprimality filter controls *which ticks supply primitive points*, while lowest terms turn a shape wall into a point deletion rather than a periodic exclusion. A density alone would not identify the delay at the first affordable board.
