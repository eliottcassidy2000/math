# Fourteen mandatory primes at the 97-class boundary

[Fermat's two price certificates](https://github.com/eliottcassidy2000/math/blob/4deeed469b56274379ae060a7265fce5a9b7b867/research/fermat-gilbreath-row238-cardinality96-integral-exclusion.md) exclude 96 paid classes at any prime cap. Keeping their weights fixed gives necessary conditions for exactly 97 classes:

- **14 primes must occur whichever phase is used at 47:** 59, 79, 83, 89, 97, 101, 107, 109, 113, 131, 137, 151, 157, 163.
- In the phase-35 branch, six more are compulsory: **139, 149, 181, 193, 211, 269**. If 47 is omitted, both branches apply.
- At most **one paid class can cover just one rigid hole**. In particular at most one paid prime is above 2241, even though there is no cap.
- Exact checks with one pinned class leave **15 of the 97 legal residues meeting holes at 269** in the phase-35 branch. At 163 the corresponding counts are 16 of 33 in the phase-18 branch and 11 of 33 in the phase-35 branch. Nonrejection is not feasibility.

## Rank loss and shared offset

Take the top 97 paid prime capacities, allowing duplicate copies of the largest singleton weight for expensive fresh names. Add the four largest weights on distinct holes for the retained singleton channels and the maxima at 61, 71, 809. The excess above demand is 11,346,967 and 9,862,351 respectively. Dropping a prime with capacity m in the top list takes away m and restores at most the rank-98 capacity. If the net loss exceeds the slack, the prime is compulsory. Enforcing two paid singleton classes replaces at least two rank-97-or-better slots by singleton weights, at a loss of at least 18,994,392 or 19,311,530. Both losses exceed the slack. All holes are even and in [0,4482], so a prime above 2241 has no two distinct holes in a single class.

Pin a compulsory residue, and debit its holes from all future weights. One paid slot is spent. This is the [shared-offset screen](https://github.com/eliottcassidy2000/math/blob/398e49e5e02a31af18cdc40a0d0ac009f83f348c/research/lagrange-gilbreath-row238-cap601-conditional-overlap-screen.md), but the constraint on the residual list is now **rank** rather than prime cap.

## Exact replay

Run with Fermat's [pinned JSON weights](https://github.com/eliottcassidy2000/math/blob/c40158a535ab02c4ad458369f77061e4e546d590/research/data/fermat-row238-cardinality96-two-branch-integer-duals.json) loaded as D.

```python
from math import isqrt
def prime(p): return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
Q,U,old=D['marked'],D['holes'],set(D['retained_primes'])
P=[p for p in range(2,2242) if prime(p) and p not in old]
free=[61,71,809]
G={}
for p in P+free:
    G[p]={}
    bad={q%p for q in Q}
    for i,u in enumerate(U):
        if u%p not in bad: G[p].setdefault(u%p,set()).add(i)
for e in D['leaves']:
    r,w=e['branches']['47'][0],e['w']
    G47={r:G[47][r]}
    def best(p,E):
        return max((sum(w[i] for i in B&E)
                    for B in (G47 if p==47 else G[p]).values()), default=0)
    all_holes=set(range(len(U)))
    def top(E,excluded,n):
        singles=sorted((w[i] for i in E),reverse=True)
        paid=sorted([best(p,E) for p in P if p not in excluded]
                    +[singles[0]]*97,reverse=True)
        return paid, sum(paid[:n])+sum(singles[:4])+sum(best(p,E) for p in free)
    L,S=top(all_holes,set(),97)
    slack=S-sum(w)
    assert slack=={18:11346967,35:9862351}[r]
    required=[p for p in P if best(p,all_holes)-L[97]>slack]
    core=[59,79,83,89,97,101,107,109,113,131,137,151,157,163]
    assert required==sorted(core+([139,149,181,193,211,269] if r==35 else []))
    assert 2*(L[96]-max(w))>slack
    for p,num in ([(163,16)] if r==18 else [(163,11),(269,15)]):
        survivors=[]
        for t,A in G[p].items():
            E=all_holes-A
            if top(E,{p},96)[1]>=sum(w[i] for i in E): survivors.append(t)
        assert len(survivors)==num
```

These conditions do not exclude budget 97. The integer paid-count bracket stays **97–109**, using [Shannon's three-for-two witness](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md). This concerns the finite composite fence, not simultaneous primality of the marked sites.
