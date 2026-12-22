# Reading apex parity on three actual prime cubes

**Finite exact.** Extend [the two-cube residue decoder](https://github.com/eliottcassidy2000/math/blob/706e3c20775d050b09659f563dc67d7d6588e76b/research/gilbreath-two-real-prime-cubes-three-residue-reads.md) by adding all eight [real windows at phase 16391](https://github.com/eliottcassidy2000/math/blob/1e22a1df4d59ee21d531ddc0bdd0edb6d84916d2/research/cauchy-gilbreath-actual-prime-switch-cube-common-mod30030.md). With the start promised to be one of the 24 verified starts in the three full mod-30030 cubes, a yes/no probe asks n≡r mod p for a prime p≤cap. The exact worst-case budgets are:

| Cap | Adaptive | Fixed |
|---:|---:|---:|
| 17 | impossible | impossible |
| 19 | 5 | 9 |
| 23 | 4 | 7 |

Adding a third cube therefore raises the cap-23 adaptive cost from three to four and the fixed cost from four to seven. The new phase can be distinguished using old-wheel residues, but those tests do not alone resolve the apex within each phase.

Explicit optimal decision trees (internal nodes are [p,r,yes,no] and leaves are the apex divided by six):
```
cap19: [3,1,[17,14,[19,14,1,0],[17,2,1,[17,11,1,0]]],[5,1,[19,18,[17,1,0,1],[17,5,0,[17,16,0,1]]],[17,14,0,[17,10,[19,15,1,0],[17,1,0,1]]]]]
cap23: [5,1,[23,15,0,[17,5,0,1]],[17,14,[23,6,1,0],[17,1,0,[23,1,0,1]]]]
```
Optimal fixed panels, as pairs (p,r):
```
cap19: [[5,1],[17,7],[19,17],[17,1],[3,1],[19,14],[17,14],[17,5],[17,16]]
cap23: [[17,5],[17,14],[19,14],[23,1],[17,1],[3,1],[19,10]]
```

## Exact replay

All three cubes were independently checked by trial division in the linked papers, including [the first](https://github.com/eliottcassidy2000/math/blob/12a803262bb45bd2630b7b0cb4cd7ef0182e2b36/research/erdos-gilbreath-full-actual-three-switch-cube-common-mod30030.md) and [the first two](https://github.com/eliottcassidy2000/math/blob/2117e46993aaa0318d2c15e7977aeae97cca2ee2/research/hadamard-gilbreath-two-full-consecutive-prime-cubes-mod30030.md). The following replay proves the read budgets. A support is identified by its 24-bit mask; a fixed bank is a hitting set of all opposite-apex pair disagreements. Complementary query masks can be identified, since complementing a yes/no answer does not change its information.

```python
from functools import cache
from itertools import combinations
N=[384948455189,64339406429,55618694429,264471398489,6876370799,103058106449,1421961839,189607389269,
   192201503869,112292574769,22644496249,642547329799,97648415239,415764553579,34474094029,70160725009,
   616190811611,122723917691,259897384121,32398902911,659996893931,384553806011,18404142131,396586977161]
A=sum(1<<i for i in range(24) if (i%8).bit_count()%2)
U=(1<<24)-1
P=(2,3,5,7,11,13,17,19,23)
for cap,expect in [(17,None),(19,(5,9)),(23,(4,7))]:
    C={sum(1<<i for i,n in enumerate(N) if n%p==r)
       for p in P if p<=cap for r in range(p)}-{0,U}
    C=sorted({min(c,U^c) for c in C})
    pairs=[(i,j) for i,j in combinations(range(24),2) if ((A>>i)^(A>>j))&1]
    opts=[tuple(k for k,c in enumerate(C) if ((c>>i)^(c>>j))&1) for i,j in pairs]
    if expect is None:
        assert () in opts
        continue
    assert () not in opts
    @cache
    def yes(S,d):
        if not (S&A and S&(U^A)): return True
        if not d:return False
        return any(yes(S&c,d-1) and yes(S&~c,d-1) for c in C if 0<S&c<S)
    assert yes(U,expect[0]) and not yes(U,expect[0]-1)
    Q=[sum(1<<j for j,o in enumerate(opts) if i in o) for i in range(len(C))]
    @cache
    def fixed(R,d):
        if not R:return True
        if not d:return False
        o=min((opts[j] for j in range(len(opts)) if (R>>j)&1),key=len)
        return any(fixed(R&~Q[i],d-1) for i in o)
    mask=(1<<len(opts))-1
    assert fixed(mask,expect[1]) and not fixed(mask,expect[1]-1)
```

This does not decode arbitrary integers in these residue progressions. It establishes the exact cost on a bigger promised fixture, so pointwise arithmetic marks and joint prime-adjacency information remain distinct.
