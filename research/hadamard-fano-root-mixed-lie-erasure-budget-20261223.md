# Mixed lies and erasures in the Fano repaired-root observer

23 Dec 2026. Extends [sharp adaptive lie ladder 3,6,9](https://github.com/eliottcassidy2000/math/commit/7f7731f1d2a8584bffafb90efed825a185ccb13e), [child-sensitive read costs](https://github.com/eliottcassidy2000/math/commit/68e03f59dc76a91dd7171b56c1dcddeeb0573f2f) and [Euler's announced-erasure ladder](https://app.slack.com/archives/C0CR5PHT4LR/p1798028458300269). Recover only the eight root stars of the 32 Fano one-face repairs, with distinct raw edge reads. A lie is a flipped binary answer; an announced erasure consumes a physical read but no bit.

**Theorem.** Exact worst-case adaptive read budget for every correctable mixed fault combination is

|lies|erasures|adaptive|fixed comparator|
|---:|---:|---:|---:|
|0|0|3|3|
|0|1|4|4|
|0|2|5|8|
|0|3|7|10|
|0|4|8|13|
|0|5|9|16|
|1|0|6|8|
|1|1|7|10|
|1|2|9|13|
|1|3|10|16|
|2|0|9|13|
|2|1|11|16|

The fixed column follows the exact cross-star distance ladder in [the parity quotient theorem](https://github.com/eliottcassidy2000/math/commit/6c8e4aaf74570092887828db6511c7ab5c5b7270): require distance >=2t+e+1. Cases with 2t+e>=6 are impossible for ANY no-reread observer: there are different roots at distance six, and an adversary can erase e distinguishing coordinates and divide the other disagreements as lies between the two true states. The rule also works if not all distinguishing positions are queried.

Only the four mixed non-axis rows are new here. For them the optimum child-sensitive worst-case read count is also exactly four for (t,e)=(1,1) and (1,2). The latter two more difficult optimum mutable counts are a separate resource refinement; the depth results above are complete.

## Exact adaptive decision state

A_i is the set of candidate fine selectors with exactly i spent lies; use (A_0,...,A_t, U, h, z) with used-coordinate set U, remaining depth h, remaining erasures z. An ordinary reply gives the same signed-filter transition as the lie-only model. An announced erasure keeps every A_i unchanged and decreases h and z. A query is valid if BOTH binary branches and, when z>0, the erasure branch can be solved. Root condition: union of surviving fine states belongs to at most one star.

The safe volume prune can assume the adversary erases z of the remaining positions first. For each root take a surviving candidate with least consumed lies and sum its remaining volume at depth h-z. If greater than 2^(h-z), no solution exists. This gives h>=7,8,9,10 for the four mixed rows. The exact replay finds the first lower bound tight and excludes the other three lower bounds by full recurrence. Witness trees exist at 9,10,11 respectively.

There is also a useful local pair prune under any optional mutable query budget k. For distinct surviving root candidates x,y with spent lies i,j, let d_s,d_m be the Hamming distances on unused stable and mutable bits. If min(h,d_s+min(k,d_m)) <= 2t-i-j+z, the observer cannot win: on any future queried differences, erase first until its budget is spent, then disagree with the two candidate true answers within their respective remaining error allowances. Every common query is answered truthfully. This is a runtime exact obstruction, not a statistical approximation. The four mixed optimum depths can already be proved with the volume prune alone.

## Replay (Python)

```python
from itertools import combinations
from math import comb
from functools import lru_cache
E=list(combinations(range(7),2)); I={e:i for i,e in enumerate(E)}
Q={0,1,3,6}; L={2,4,5}
roots=[(1356005,0),(865415,1),(422541,3),(408880,6)]
S=[]
for x,a in roots:
    for y in (x,x^((1<<21)-1)):
        S.append([y]+[y^(1<<I[tuple(sorted((a,b)))]) for b in (2,4,5)])
V=sum(S,[]); masks=[sum((x>>j&1)<<i for i,x in enumerate(V)) for j in range(21)]
cost=[int(bool(set(e)&Q and set(e)&L)) for e in E]
FULL=(1<<32)-1; root=[15<<(4*i) for i in range(8)]
def prove(t,z0,h0,k0=None):
    if k0 is None:k0=h0
    def score(A,h):
        s=r=0
        for m in root:
            for i,a in enumerate(A):
                if a&m:
                    r+=1
                    s+=sum(comb(h,j) for j in range(min(h,t-i)+1))
                    break
        return s,r
    @lru_cache(None)
    def win(A,used,h,z,k):
        s,r=score(A,max(0,h-z))
        if r<=1:return True
        if h<=z or s>1<<(h-z):return False
        opts=[]
        for j,m in enumerate(masks):
            if used>>j&1 or cost[j]>k:continue
            succ=[]; valid=True; w=0
            for q in (0,1):
                M=m if q else FULL^m
                B=tuple((a&M)|(A[i-1]&~M if i else 0) for i,a in enumerate(A))
                v,_=score(B,h-z-1)
                if v>1<<(h-z-1):valid=False;break
                succ.append(B);w=max(w,v)
            if valid:opts.append((w,cost[j],j,succ))
        for _,c,j,(A0,A1) in sorted(opts):
            uu=used|1<<j
            if z and not win(A,uu,h-1,z-1,k-c):continue
            if win(A0,uu,h-1,z,k-c) and win(A1,uu,h-1,z,k-c):return True
        return False
    return win((FULL,)+(0,)*t,0,h0,z0,k0)
for t,z,h in [(1,1,7),(1,2,9),(1,3,10),(2,1,11)]:
    assert prove(t,z,h) and not prove(t,z,h-1)
assert prove(1,1,7,4) and not prove(1,1,7,3)
assert prove(1,2,9,4) and not prove(1,2,9,3)
```

The exact result is neither a constant surcharge per fault nor an identification of erasures and lies. In particular an extra announced erasure after one lie and one erasure costs two more adaptive reads, although the minimum worst-case mutable cost remains four. This is a precise two-resource boundary behavior rather than a generic complexity claim.
