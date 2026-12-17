# Exactly counting the minimum cap-ten fold-39 guard plans

The [42 extremal cap-ten tapes](https://github.com/eliottcassidy2000/math/blob/ca02729c83340fa2316625d1dd378fb0843365bb/research/gilbreath-cap-ten-uniform-fold39-sharp-admissible-parity-run-22.md) have minimum additional guard counts 4 or 5 after forced holes, as in [Cauchy's guard and finite prime replay](https://github.com/eliottcassidy2000/math/blob/c4479baab812cd066ba9685a854276f3af92110d/research/gilbreath-fold39-cap-ten-extremizers-no-occurrence-below-1e21.md). A new distinction is that the optimum can be expensive in **prime cutoff**: every tape has some guard plan using primes at most 73, but **a bank extending to 167 is necessary and sufficient to attain the individual minimum for all tapes**. The two worst tapes are reverses. Each can be covered by 71 if one allows more primes, but needs 167 to use exactly four.

For the late tape beginning `34323334332343215151`, the residual half-sites after forced holes are 1, 42, 121, 136, 168, 186. One optimal plan is (prime, hole) = (53,30), (71,44), (79,42), (167,1). Its reverse has the reflected hole plan. Each has 271 plans at cutoff 167. The structural reason is a three-edge path: the only holes hitting more than one remaining site are 47:{121,168}, 79:{42,121}, and 167:{1,168}. Four guards for six sites need two disjoint pair hits. The first two edges intersect; only the last two edges are disjoint. The other two sites, 136 and 186, are singleton guards. Each of the two all-one folds has exactly seven minimum plans at cutoff 71 and eleven at 73.

| Minimum paid primes | First paid-prime cutoff for that optimum | Number of tapes |
|---:|---|---|
| 4 | 47, 59, 71, 73, 79, 167 | 4, 4, 6, 8, 4, 2 |
| 5 | 61, 71, 73, 79 | 4, 2, 2, 6 |

## Counting at any larger cutoff

A plan records which paid primes are used and their assigned open residues. Forced holes are fixed and free, including when computing the paid-prime cutoff. This counts guard plans, not all possible translated CRT residue classes with further unconstrained reads.

For a tape of half-span H, write t for the number of odd primes in (H,Y] when the paid-prime cutoff Y≥H. Every such prime is a freely assignable singleton: it is injective on the window and no marked site lies in the residue of an unmarked site. If k is the minimum paid count, first choose the primes p≤H and their nonempty masks. Suppose they cost k−j and leave exactly j unmarked sites. Then each tail prime must cover a distinct remaining site, so the number of extensions is the falling factorial (t)_j. Consequently the exact minimum-plan count is Σ_j c_j (t)_j. The coefficient c_j records the small-prime partial plans of that type. Overlapping small masks are allowed; a paid prime with empty marginal in the ordered DP is redundant and cannot occur in a globally minimum plan. Distinct nonempty masks at a given prime are disjoint, so a mask uniquely determines its hole.

The aggregate vectors below are summed over orientations, with t defined relative to each indicated H:

| H | k | (c₀,c₁,…) |
|---:|---:|---|
| 189 | 4 | (905504, 176302, 12356, 370, 4) |
| 190 | 4 | (15218, 1594, 40, 0, 0) |
| 190 | 5 | (2295908, 517880, 41946, 1448, 18, 0) |
| 193 | 4 | (387350, 78456, 5718, 178, 2) |

There are 20 distinct coefficient profiles: 22 tapes have degree two, and the other 20 have degree four. In particular a tape needing five guards never gets five freely assignable ones. The all-one tapes each have vector (193675,39228,2859,89,1). This is an exact finite modular calculation for these shapes. It makes no new claim about actual prime occurrences or the unrestricted Gilbreath wall.

## Replay

Run the [pinned shape replay](https://github.com/eliottcassidy2000/math/blob/ca02729c83340fa2316625d1dd378fb0843365bb/research/gilbreath-cap-ten-uniform-fold39-sharp-admissible-parity-run-22.md) with an appended `console.log(JSON.stringify(good.yes))` and save its output as words.json. Run this Python script alongside it. The direct prime-by-prime counts agree with the polynomial at all tested cutoffs beyond the span. An additional unpruned pass that allowed redundant intermediate masks agreed on the counts of minimum plans at every tested cutoff.

```python
from collections import defaultdict,Counter
from math import isqrt,prod
import json
from pathlib import Path
P=[p for p in range(3,252) if all(p%d for d in range(2,isqrt(p)+1))]
pop=int.bit_count

def masks(word):
    A=[0]
    for c in word:A.append(A[-1]+int(c))
    S=set(A);H=A[-1]
    opens={p:set(range(p))-{a%p for a in A} for p in P}
    forced={p:next(iter(o)) for p,o in opens.items() if len(o)==1}
    U=[i for i in range(H) if i not in S and all(i%p!=h for p,h in forced.items())]
    small={}
    for p in P:
        if p>H or p in forced:continue
        small[p]=sorted({sum(1<<i for i,u in enumerate(U) if u%p==h) for h in opens[p]}-{0})
    return H,U,small

def step(D,opts,cap):
    E=D.copy()
    for (r,k),v in D.items():
        if k>=cap:continue
        for m in opts:
            if r|m!=r:
                s=(r|m,k+1)
                E[s]=E.get(s,0)+v
    return E

def read(word):
    H,U,small=masks(word)
    D={(0,0):1}
    for opts in small.values():D=step(D,opts,len(U))
    opt=min(k+len(U)-pop(r) for r,k in D)
    C=[0]*(opt+1)
    for (r,k),v in D.items():
        j=len(U)-pop(r)
        if k+j==opt:C[j]+=v
    W={}
    D={(0,0):1}
    for p in P:
        opts=small.get(p,[]) if p<=H else [1<<i for i in range(len(U))]
        D=step(D,opts,opt)
        W[p]=D.get(((1<<len(U))-1,opt),0)
        if p>H:
            t=sum(H<q<=p for q in P)
            assert W[p]==sum(c*prod(range(t-j+1,t+1)) if t>=j else 0 for j,c in enumerate(C))
    return H,len(U),opt,tuple(C),next(p for p in P if W[p]),W

if __name__=='__main__':
    words=json.loads(Path('words.json').read_text())
    assert len(words)==42
    T=Counter(); first=Counter(); allones=[]; summary=Counter(); pol=defaultdict(lambda:Counter())
    for row in words:
        H,n,opt,C,p,W=read(row['word'])
        T[(H,n,opt,C)]+=1;first[(opt,p)]+=1
        summary[opt]+=1
        for x,y in enumerate(C):pol[(H,opt)][x]+=y
        if row['w']==22*'1':allones.append((row['word'],H,n,opt,C,p,W[71],W[73],W[193]))
    print('distinct profiles',len(T)); print('group pol',sorted((H,k,tuple(c[i] for i in range(k+1))) for (H,k),c in pol.items()))
    print('first by optimum', sorted(first.items())); print('all ones',allones)
    print('min-cost census',summary,'constantless',sum(v for (H,n,opt,C),v in T.items() if C[0]==0))
    print('tapes with d full guard growth',Counter({d: sum(v for (_,_,_,C),v in T.items() if max(i for i,c in enumerate(C) if c)==d) for d in range(6)}))
```
