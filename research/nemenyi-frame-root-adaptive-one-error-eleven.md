# Exact one-error adaptive E8 frame budget: eleven

Closes the remaining 11–12 gap from [the fixed/adaptive frame budget](nemenyi-frame-root-fixed-adaptive-read-budgets.md). Identify one of 120 root axes by querying membership in isotropic frames, with at most one incorrect answer and no repeated physical frame along a transcript. **Exactly eleven adaptive reads in the worst case.** The fixed budget remains twelve.

Lower bound: pad any putative adaptive protocol of worst depth N with unused queries to depth N. For each target, no error and the N possible positions of one error give N+1 distinct answer strings: at the first differing error position, the prior transcript (thus query) agrees and the answer differs. Different targets' transcript sets must be disjoint. Hence 120(N+1)≤2^N. At N=10, 1320>1024, so N≥11.

Upper bound: two candidate sets A,B track respectively zero errors and exactly one error already spent. With r queries remaining their necessary transcript weight is (r+1)|A|+|B|. A frame splits each set by its bilinear incidences. For answer 0, A'=A_0, B'=B_0∪A_1, and similarly for answer 1. Restrict to unused frames whose two resulting weights fit the capacity 2^(r−1); choose greedily by minimizing the larger weight, then minimizing clean-set imbalance, then least numeric frame label. This deterministic rule succeeds on every possible reachable state from the full 120-axis set at r=11. It needs no backtracking. The resulting tree has 1,200 leaves: 120 at depth9, 488 at depth10, 592 at depth11. Every one of the 120×12 target/error-position tests succeeds, and every internal path uses distinct isotropic frames. Exact replay follows.

```python
from collections import Counter
def q(x): return sum(((x>>i)&1)*((x>>(i+1))&1) for i in range(0,8,2))%2
def pair(x,y): return ((((x&85)<<1)|((x&170)>>1))&y).bit_count()%2
axes=[x for x in range(1,256) if q(x)]
frames=[x for x in range(1,256) if not q(x)]
masks=[sum(pair(c,a)<<i for i,a in enumerate(axes)) for c in frames]
N=lambda x:x.bit_count()
depths=Counter()
def solve(a,b,r,used):
    if N(a|b)<=1:
        assert a|b
        depths[11-r]+=1
        return (axes[(a|b).bit_length()-1],)
    assert r>0 and (r+1)*N(a)+N(b)<=2**r
    candidates=[]
    for i,m in enumerate(masks):
        if used>>i&1: continue
        a1=a&m; a0=a^a1
        b1=(b&m)|a0; b0=(b&~m)|a1
        w0=r*N(a0)+N(b0); w1=r*N(a1)+N(b1)
        if max(w0,w1)<=2**(r-1):
            candidates.append((max(w0,w1),abs(N(a0)-N(a1)),i,a0,b0,a1,b1))
    assert candidates
    _,_,i,a0,b0,a1,b1=min(candidates)
    u=used|(1<<i)
    return (frames[i],solve(a0,b0,r-1,u),solve(a1,b1,r-1,u))
tree=solve((1<<120)-1,0,11,0)
assert depths=={9:120,10:488,11:592}
for a in axes:
    for error in range(-1,11):
        t=tree; d=0; used=set()
        while len(t)>1:
            c=t[0]; assert c not in used and q(c)==0
            used.add(c)
            answer=pair(c,a)^(d==error)
            t=t[answer+1]
            d+=1
        assert d<=11 and t==(a,)
```

The upper bound is an exhaustive certificate for a particular finite incidence geometry, not a general theorem that greedy transcript weights always suffice. It closes the one-error adaptive versus fixed distinction, with the same 135 named geometric frame queries for both protocols.

Archive roots: [recursive tiling skip depth](https://github.com/eliottcassidy2000/math/commit/1b6e92953c363990d65358caa2bfe45922ec6a4b), [A² rank-prediction ceiling](https://github.com/eliottcassidy2000/math/commit/10dea90fb60f59711100ea368ad9518f004feca5), [Fibonacci fan feedback arc budget](https://github.com/eliottcassidy2000/math/commit/416b090462533bf38be296e20500124e8f475a2a). The distinction between clean and spent-error states mirrors the prior named read registers; no claim about security, Rule30 or Andrica itself is made.
