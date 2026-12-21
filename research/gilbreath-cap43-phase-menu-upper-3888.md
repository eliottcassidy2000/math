# A 3888-phase menu certificate at prime cap 43

For the six-contrast Gilbreath palette (1152,1158), this supplies an explicit upper bound complementary to the [576 lower bound](https://github.com/eliottcassidy2000/math/blob/5a5f5b4ba799dfdd00502c453d5d3205333cb415/research/gilbreath-cap43-common-primes-phase-product-lower-bound.md). Use the common named prime bank 19, 23, 29, 31, 37, 41, 43. The seven half-offset residue menus, in that order, are [[6,9,5,12],[8,16,19],[10,13,27],[3,6],[29,4,27],[2,9,37,5,12,33],[17,36,20]]. Their cardinalities multiply to 3888. Each word can select one phase per menu to guard its seven optional holes without hitting any of its desired sites, as verified below.

```python
P=[19,23,29,31,37,41,43]
M=[[6,9,5,12],[8,16,19],[10,13,27],[3,6],[29,4,27],[2,9,37,5,12,33],[17,36,20]]
assert __import__('math').prod(map(len,M))==3888
for w in range(128):
    T={1155*j for j in range(8)}|{8661}
    H=[]
    for j in range(7):
        a=1155*j+576
        b=a+3
        x,y=(b,a) if w>>j&1 else (a,b)
        H.append(x); T.add(y)
    R={0}
    for p,menu in zip(P,M):
        F={x%p for x in T}
        masks={sum(1<<j for j,x in enumerate(H) if x%p==r)
               for r in menu if r not in F}
        R={x|y for x in R for y in masks}
    assert 127 in R
```

The exact product optimum at cap 43 is therefore in [576,3888], allowing either of the two named banks. Searching for small menus produced the upper witness; the replay, not the search, certifies it. This neither needs nor proves simultaneous primality and does not certify a common background fence.
