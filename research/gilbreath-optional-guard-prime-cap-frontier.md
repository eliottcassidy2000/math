# Prime-size filtration of the optional Gilbreath guard graph

The [three-palette matching law](https://github.com/eliottcassidy2000/math/blob/ba9f8baad4fbca923f747e87598fdb9404d5245c/research/hadamard-gilbreath-minimum-contrast-parity-guard-graph.md) concerns unrestricted guard primes. The filtered law has two different cutoffs, both sharp:

| Actual gaps | First cap where every word can guard the optional holes | First cap where every word attains its unrestricted guard count |
| --- | ---: | ---: |
| 54,156 | 43 | 227 |
| 78,132 | 47 | 149 |
| 1152,1158 | 41 | 2311 |

Thus the longer palette with apex contrast six is actually easiest to make feasible under a small cap, but hardest to optimize for number of guards. For it, cap 67 gives numbers of words 1,6,44,62,15 at budgets 1,4,5,6,7; cap 2309 gives 1,30,64,30,3; cap 2311 restores 1,36,60,28,3. The cap 2309 loss occurs at masks 68,70,76,78,100,102,108,110, with bit one meaning B is the optional hole.

## Exact certificate

At each prime all admissible residue classes give a seven-bit mask of covered optional holes. Update the exact minimum with the choice of one mask or zero, never combining two classes at the same prime. This keeps the named color even where two edges have the same uncolored matching effect. Verify every word up to the stated candidate cutoff, the word witnessing failure immediately below it, and the comparison with the unrestricted formula.

```python
from math import isqrt
from collections import Counter
P=[p for p in range(3,2312,2) if all(p%d for d in range(2,isqrt(p)+1))]
for S,a,feas,opt in [(105,27,43,227),(105,39,47,149),(1155,576,41,2311)]:
    target={cap:Counter() for cap in [feas-1,feas,opt-1,opt,67,2309,2311]}
    deficits={cap:[] for cap in target}
    for w in range(128):
        T={j*S for j in range(8)} | {7*S+a}
        H=[]
        for j in range(7):
            A,B=j*S+a,(j+1)*S-a
            H.append(B if w>>j&1 else A)
            T.add(A if w>>j&1 else B)
        counts=[sum(w>>j&1 for j in range(i,7,2)) for i in range(2)]
        goal=1 if w==127 else 7-min(counts[0],4-counts[0])-min(counts[1],3-counts[1])
        dp=[0]+[99]*127
        previous=0
        for p in P+[2312]:
            for cap in target:
                if previous<=cap<p:
                    target[cap][dp[127]]+=1
                    if dp[127]!=goal: deficits[cap].append(w)
            previous=p
            if p>2311: break
            blocked={t%p for t in T}
            cover={}
            for j,x in enumerate(H):
                r=x%p
                if r not in blocked: cover[r]=cover.get(r,0)|(1<<j)
            new=dp[:]
            for mask,v in enumerate(dp):
                if v==99: continue
                for m in cover.values():
                    new[mask|m]=min(new[mask|m],1+v)
            dp=new
    assert target[feas-1][99]>0 and target[feas][99]==0
    assert deficits[opt-1] and not deficits[opt]
    if S==1155:
        assert deficits[2309]==[68,70,76,78,100,102,108,110]
        assert target[67]=={1:1,4:6,5:44,6:62,7:15}
```

This certificate only concerns seven optional holes; it does not cover the background or prove simultaneous primality.
