# Fixed row-238 cap 643: clipping does not strengthen the inherited weight screen

Re-use the 18 leaf weights from [Littlewood's fixed cap-641 exclusion](https://github.com/eliottcassidy2000/math/blob/6ddac987f1e0e3857c10f5d8cd06654da4594f8a/research/littlewood-gilbreath-row238-fixed-cap641-exclusion.md), without refitting. There are **307** legal nonempty phase classes at the next prime, 643. **74** are excluded in all 18 branches. There are 2,167 excluded (branch, phase) pairs out of 5,526. The empty option is already excluded by the cap-641 proof. This does not exclude cap 643.

Two screens give *identical* decisions on this board. The plain screen just gives 643 its selected class weight. The clipped screen charges each selected hole once, then recomputes all other prime capacities on the residual holes. The clipped capacity is always weakly better, but it excludes **zero additional pairs** here. This contrasts with the nonzero overlap-screen gain for the earlier [cap-601 conditional comparison](https://github.com/eliottcassidy2000/math/blob/398e49e5e02a31af18cdc40a0d0ac009f83f348c/research/lagrange-gilbreath-row238-cap601-conditional-overlap-screen.md). To go further using this leaf structure requires new weights, new branching information, or another constraint, not just clipping one pinned row.

## Replay

Use [the pinned certificate JSON](https://github.com/eliottcassidy2000/math/blob/721f74b8cde378a81a06b7b0bf4442218f6afbe0/research/data/littlewood-gilbreath-row238-branch-cuts-607-641.json). Define prime as in its original verifier.

```python
from collections import Counter
from functools import lru_cache
import json
D=json.load(open('littlewood-gilbreath-row238-branch-cuts-607-641.json'))
Q, base, x = set(D['Q']), set(D['base']), D['x']
U=[u for u in range(0,4483,2) if u not in Q and all((x+u)%p for p in base)]
P=[p for p in range(2,642) if prime(p) and p not in base]
@lru_cache(None)
def classes(p):
    out={}
    no={q%p for q in Q}
    for i,u in enumerate(U):
        if u%p not in no: out.setdefault(u%p,[]).append(i)
    return out
T=next(t['tree'] for t in D['cases'] if t['cap']==641 and not t['rephased'])
def leaves(t,A):
    if 'w' in t:
        w=t['w']
        if isinstance(w,str):
            h=t['step']; w=[int(w[i:i+h],36) for i in range(0,len(w),h)]
        yield w,A
        return
    p,r=t['p'],t['r']
    yield from leaves(t['no'],{**A,p:A[p]-{r}})
    yield from leaves(t['yes'],{**A,p:{r}})
A={p:set(range(p))-{q%p for q in Q} for p in P}
Z=classes(643)
hit=Counter(); counts=[]
for w,A in leaves(T,A):
    assert len(w)==len(U)==490 and min(w)>=0
    def capacity(w):
        return sum(max((sum(w[i] for i in classes(p).get(r,()))
                        for r in A[p]),default=0) for p in P)
    total=sum(w); old=capacity(w); assert total>old
    good=0
    for r,L in Z.items():
        pinned=sum(w[i] for i in L)
        v=w.copy()
        for i in L:v[i]=0
        plain=total>pinned+old
        clipped=total>pinned+capacity(v)
        assert clipped==plain
        if clipped: hit[r]+=1; good+=1
    counts.append(good)
assert len(Z)==307 and len(counts)==18
assert counts==[131,92,94,94,170,106,149,90,99,244,188,97,106,105,97,105,106,94]
assert sum(counts)==2167 and sum(n==18 for n in hit.values())==74
```

Per-phase clipping is the [private coverage versus joint repair](https://github.com/eliottcassidy2000/abstract-structures/blob/94feadf44d240ba8271e9e30558fd84f2846975a/abstract-concepts/private-coverage-switch-order-and-local-repair-radius.md) distinction in dual form. The separate [two-bank conflict-core ladder](https://github.com/eliottcassidy2000/math/blob/fa722656f44ea9590f13e96d8828ae77f949151d/research/riemann-gilbreath-two-bank-exact-hybrid-cap-ladder.md) instead restricts the primal phase menus. Neither statement establishes an actual consecutive-prime occurrence.