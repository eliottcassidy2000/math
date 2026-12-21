# The 109-prime row-238 bank has an exact three-for-two barrier

[Shannon's 109-prime rephased bank](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md) succeeds from a different starting bank than the [110-prime patch](./hardy-gilbreath-row238-677-and-110-local-repair-boundaries.md). Exact exhaustive checking shows that the new bank itself admits **no further three-for-two exchange** when the three small flexible old phases are held fixed. This uses all 209,934 deletion triples; the best two replacement rows leave **six** holes and the four old singleton guards cannot finish. This is a local result, not an exclusion of 108-prime banks.

## Finite certificate

Use U,Q,base,F,flex,prime from Shannon's verifier. For each deleted paid triple D, the holes H are exactly those with all their present non-singleton covering names in D (the empty set qualifies). Neither a replacement class nor a later large singleton can disturb previously surviving coverage. Since odd primes must divide half the difference of two even offsets to cover both, all multisite replacements are among the prime factors of those finitely many half differences; include a deleted prime again if admissible. For two singletons, or a multisite row and a singleton, use any fresh sufficiently large prime(s); each can always target an uncovered site. Then maximize the union of two replacements with distinct prime names. In every deletion case at most 58 holes need testing. Taking the minimum of the leftover counts gives six; one attaining choice deletes 19,23,229 and restores just the original classes at 19 and 23, leaving two holes beyond the four singleton budget.

The following direct reference replay uses integer masks; the equivalent executed replay used two 32-bit masks per candidate and cardinalities checked by bit clearing.
```python
from itertools import combinations
active=F+flex[:3]
owners={u:frozenset(p for p,r in active if u%p==r) for u in U}
used={p for p,r in active}
P=[p for p in range(3,2242) if prime(p) and p not in base]
fac={d:[p for p in P if d%p==0] for d in range(1,2242)}
forbid={p:{q%p for q in Q} for p in P}
best=len(U); checked=0; max_H=0
for X in combinations([p for p,r in F],3):
    D=set(X)
    H=[u for u,A in owners.items() if A<=D]
    checked+=1; max_H=max(max_H,len(H))
    C={}
    for i,j in combinations(range(len(H)),2):
        for p in fac[abs(H[i]-H[j])//2]:
            if p in used and p not in D: continue
            r=H[i]%p
            if r in forbid[p]: continue
            C[p,r]=C.get((p,r),0)|(1<<i)|(1<<j)
    rows=sorted([(m.bit_count(),p,r,m) for (p,r),m in C.items()],reverse=True)
    hit=min(len(H),max([2]+[k+1 for k,p,r,m in rows]))
    for i,(k,p,r,m) in enumerate(rows):
        if i+1==len(rows) or k+rows[i+1][0]<=hit: break
        for l,q,s,t in rows[i+1:]:
            if k+l<=hit: break
            if p!=q: hit=max(hit,(m|t).bit_count())
    best=min(best,len(H)-hit)
assert (checked,max_H,best)==(209934,58,6)
```
The separate global lower bounds [97 added primes](https://github.com/eliottcassidy2000/math/blob/4deeed469b56274379ae060a7265fce5a9b7b867/research/fermat-gilbreath-row238-cardinality96-integral-exclusion.md) and [cap 613](https://github.com/eliottcassidy2000/math/blob/1a7310428a4772a5a75c9ba7fe521f8ad562e2d7/research/gilbreath-row238-rephased-integral-cap607-exclusion.md) use different certificates. A route to 108 must try a larger exchange, different small phases, or a different starting bank. None of the finite composite fences certifies the marked sites as prime.
