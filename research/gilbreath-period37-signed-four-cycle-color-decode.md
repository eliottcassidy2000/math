# Period 37: the four-cycle read first loses lift type

The [signed triangle theorem](https://github.com/eliottcassidy2000/math/blob/2084d974c40851a45e3c02ac6c74eb6f63a8cbb9/research/gilbreath-period37-signed-triangle-color-decode.md) recovers lift type from colors despite 18 location collisions. The [negative digons](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md) also preserve lift type. This stops at **simple four-cycles** (four distinct quotient vertices).

Each of the 146,880 signed simple quadrilaterals records four edge colors. Its lift is two four-cycles if the sign XOR is zero and one eight-cycle otherwise. A cyclic color word is read up to rotation and reversal; the bag forgets even the cyclic order.

| Color read | Singleton fibers | Two sites with same lift type | Two sites with opposite lift types |
|---|---:|---:|---:|
| Cyclic word | 146304 | 252 | **36** |
| Unordered bag | 145908 | 342 | **144** |

The 36 mixed cyclic fibers consist of two Frobenius orbits of length 18. The cuts in each mixed cyclic pair use disjoint direction sets; all four colors are distinct. With unordered bags there are eight Frobenius orbits of length 18.

A single *conditional* additional edge-sign read is necessary and sufficient for any mixed fiber, since at least one sign differs and the color report identifies the candidates. In the cyclic case, the number of differing physical signs is one in 20 fibers and three in 16. There is no universal fixed choice among the four color ranks: every rank is the unique discriminating sign in some fiber. If instead one predeclares which named colors can be sign-read, the sharp bank is **22 cyclic / 34 unordered**. This is not a cost claim about reading an arbitrary XOR: XOR of all four signs is the lift type itself.

For example the ordered quotient vertices (4,7,5,13) have color word (118,122,53,113) and signs (0,1,1,0), whereas (1,2,10,17) have word (122,118,113,53) and signs (0,0,1,0). The words differ by dihedral symmetry, but the lifts are respectively two four-cycles and one eight-cycle.

## Marked sign-bank proof

For each mixed fiber record the set of colors whose signs disagree on the two candidates. Every such set has odd size. In the cyclic case singleton sets force 18 distinct colors; in the bag case they force 32. Remove sets already hit. For cyclic order, the only remaining obligations are
```
{164,71,107}, {64,100,46}, {73,100,164}, {67,4,49}, {8,134,65}.
```
The first two are disjoint; the last two are disjoint from each other and from the first three. Thus four further colors are necessary and {164,64,67,8} suffice. For bags the residual sets are {30,65,107}, {64,100,46}, {8,134,65}; exactly two additional colors suffice, e.g. {65,64}.

## Exact replay

Append after the definition of colors in the linked negative-digon replay. There are binom(18,4)·3·16 signed simple quadrilaterals. Each bank witness below is an actual named edge sign.

```python
from itertools import combinations,product
from collections import Counter,defaultdict
c={(u,v,s):k for k,ls in colors.items() for u,v,s in ls}
def wordkey(w,ordered):
    if not ordered: return tuple(sorted(w))
    return min(w[i:]+w[:i] for w in [w,w[::-1]] for i in range(4))
for ordered in (True,False):
    D=defaultdict(list)
    for a,b,d,e in combinations(range(1,19),4):
        for v in [(a,b,d,e),(a,b,e,d),(a,d,b,e)]:
            P=[tuple(sorted((v[i],v[(i+1)%4]))) for i in range(4)]
            for s in product((0,1),repeat=4):
                w=tuple(c[(*x,t)] for x,t in zip(P,s))
                D[wordkey(w,ordered)].append((v,w,s))
    h=Counter(tuple(sorted(Counter(sum(s)%2 for v,w,s in A).values()))
              for A in D.values())
    assert h == ({(1,):146304,(2,):252,(1,1):36} if ordered else
                 {(1,):145908,(2,):342,(1,1):144})
    mix={k:A for k,A in D.items() if len(A)==2 and
         (sum(A[0][2])^sum(A[1][2]))&1}
    seen=set(); orbit=[]
    for k in mix:
        if k in seen: continue
        w=k; m=0
        while w not in seen:
            seen.add(w); m+=1
            w=wordkey(tuple(2*i%171 for i in w),ordered)
            assert w in mix
        orbit.append(m)
    assert orbit==[18]*(2 if ordered else 8)
    agrees=[]
    for (v,w,s),(vv,ww,ss) in mix.values():
        assert len(set(w))==4
        if ordered: assert not set(v)&set(vv)
        A=dict(zip(w,s)); B=dict(zip(ww,ss))
        agrees.append(frozenset(k for k in A if A[k]!=B[k]))
    assert Counter(map(len,agrees)) == ({1:20,3:16} if ordered else {1:83,3:61})
    forced=set().union(*(v for v in agrees if len(v)==1))
    left={v for v in agrees if not v&forced}
    residual=([[164,71,107],[64,100,46],[73,100,164],[67,4,49],[8,134,65]]
              if ordered else [[30,65,107],[64,100,46],[8,134,65]])
    assert len(forced)==(18 if ordered else 32)
    assert left=={frozenset(a) for a in residual}
    if ordered:
        ranks=set()
        for (v,w,s),(vv,ww,ss) in mix.values():
            A=dict(zip(w,s)); B=dict(zip(ww,ss))
            dif=[i for i,k in enumerate(sorted(w)) if A[k]!=B[k]]
            if len(dif)==1: ranks.add(dif[0])
        assert ranks==set(range(4))
```

The useful archive comparisons are [K4 signed comparison fibers](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), the [across-fold Rule 30 read](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7), and the [24/42 planar–solid distinction](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7). This is an exact four-vertex projection failure of the auxiliary clock, not a statement about consecutive primes.
