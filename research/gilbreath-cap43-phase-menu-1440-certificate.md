# Cap 43: a 1440-vector certificate for the six-contrast palette

This improves [Euler's 3888-vector witness](https://github.com/eliottcassidy2000/math/blob/d40931ff94306e53ebf4329cbb056c26a4613dc9/research/gilbreath-cap43-phase-menu-upper-3888.md) for the optional holes of all 128 words, keeping the same prime cap 43. It uses the other eligible seven-name bank, with 13 rather than 37. [Euler's two-extreme lower bound](https://github.com/eliottcassidy2000/math/blob/efd67cba223e77df9f2172dde58534dc5c906643/research/gilbreath-cap43-two-extremes-menu-lower-1296.md) remains in scope. These are half-offset residues.

| Prime | Permitted menu |
|---:|:---|
| 13 | 2,6,10 |
| 19 | 5,6,9,12 |
| 23 | 16,19 |
| 29 | 15,18 |
| 31 | 4,7 |
| 41 | 2,5,30 |
| 43 | 11,14,30,36,39 |

Product: 3·4·2·2·2·3·5=1440. This costs phases, not tests or composite sites. The wordwise certificate computes reachable hole subsets, one legal phase at a time, retaining the names through the whole check.

```python
from math import prod
P=(13,19,23,29,31,41,43)
D=((2,6,10),(5,6,9,12),(16,19),(15,18),(4,7),(2,5,30),(11,14,30,36,39))
assert prod(map(len,D))==1440
for w in range(128):
    T={1155*j for j in range(8)}|{7*1155+576}
    H=[]
    for j in range(7):
        pair=(j*1155+576,(j+1)*1155-576)
        bit=(w>>j)&1
        H.append(pair[bit]);T.add(pair[1-bit])
    Z={0}
    for p,M in zip(P,D):
        F={t%p for t in T}
        B={sum(1<<j for j,h in enumerate(H) if h%p==r) for r in M if r not in F}
        Z={x|b for x in Z for b in B}
    assert 127 in Z
```

Running the same two-extreme enumeration at product cap 1439 on this particular bank yields 342 distinct boundary-menu inputs, 468 boundary-and-length inputs, and 24,344 fully expanded tuples surviving the per-hole union prefilter. All these tuples fail some exact word check. Thus 1440 is also exact for the bank in the table. This is not a proof of prime occurrence, nor does the guard certificate cover the fixed background holes.
