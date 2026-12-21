# At rephased cap 647, four outside phases do not suffice

The [two-bank conflict-core ladder](https://github.com/eliottcassidy2000/math/blob/d17701a70bcf15680905039d90b287ce3d2a846c/research/riemann-gilbreath-two-bank-exact-hybrid-cap-ladder.md) requires at least four phases outside the Euclid/Heraclitus cap-683 menus at rephased cap 647. The exact one-phase-per-prime calculation still permits four at the *core-touch* level. But **every four-phase candidate leaves offset 3796 uncovered**, in a core that needs full coverage. Thus at least **five** outside phases are needed at cap 647. This is not an exclusion of the unrestricted cap.

The 15 groups are exactly the nine conflict cores followed by the six unreadable singleton offsets, in the published order. At most four untouched groups are possible with four free large singletons. The distinct-prime union calculation gives maxima **0,4,7,9,11** after at most 0,1,2,3,4 outside phases. Therefore in the only remaining budget-four case exactly 11 groups are touched and every untouched group consumes one free singleton. Every offset outside those four untouched groups must be covered by some small prime.

The four possible untouched sets and six selections are as follows. Assignments list (prime, residue). In all rows, 3796 is outside the untouched groups and none of the allowed small-prime residues covers it after the replacement.

| Untouched group IDs | Four named outside phases |
|---|---|
| 6,10,11,14 | (139,77), (167,114), (257,213), (331,75) |
| 11,12,14,15 | (167,114), (193,192), (241,99), (331,75) |
| 11,12,14,15 | (167,114), (241,99), (331,75), (421,192) |
| 2,10,11,14 | (167,114), (241,99), (257,213), (331,75) |
| 3,6,11,14 | (167,114), (193,192), (257,213), (331,75) |
| 3,6,11,14 | (167,114), (257,213), (331,75), (421,192) |

In fact 3796 belongs to group **9** at 647. The four untouched sets all include groups 11 and 14, the unreadable offsets 1038 and 2746. This illustrates the difference between touching a core and repairing it: group 9 is always touched, but still contains a dead offset in all six cases.

## Exact replay

Take Q,U,common,options,cores from the [original conflict note](https://github.com/eliottcassidy2000/math/blob/5dfd1a91dc80c1c047a83020823f0955c61fdd59/research/heraclitus-gilbreath-row238-cap677-five-hybrid-conflict-cores.md) and extra from the pinned ladder. The recurrence retains the least budget for each *exact* touched mask. Each prime is processed once, and reads only the previous prime's state map. It does not discard dominated residue masks when recovering assignments.

```python
cap=647
old={p:set(rs) for p,*rs in common+options if p<=cap or p==809}
missing=sorted(u for u in U if all(u%p not in rs for p,rs in old.items()))
assert missing==[192,1038,1498,2392,2746,4068]
K=cores+extra[cap]+[[u] for u in missing]
assert len(K)==15 and 3796 in K[8]
M={}
for p,rs in old.items():
    forbidden={q%p for q in Q}|rs
    M[p]={r:sum(1<<i for i,S in enumerate(K) if any(u%p==r for u in S))
          for r in {u%p for S in K for u in S}-forbidden}
D={0:0}
for rows in M.values():
    E=D.copy()
    for m,k in D.items():
        if k==4: continue
        for s in set(rows.values()):
            t=m|s
            E[t]=min(E.get(t,5),k+1)
    D=E
assert [max(m.bit_count() for m,d in D.items() if d<=k)
        for k in range(5)]==[0,4,7,9,11]
goals={m for m in D if m.bit_count()==11}
assert len(goals)==4
for goal in goals:
    bad=tuple(i+1 for i in range(15) if not (goal>>i&1))
    needed=[(p,r,m) for p,rows in M.items() for r,m in rows.items()
            if not (m & ~goal)]
    seen=set(); answers=set()
    def search(mask,A):
        key=tuple(sorted(A))
        if key in seen:return
        seen.add(key)
        if mask==goal:
            assert len(A)==4
            answers.add(key); return
        if len(A)==4:return
        pending=goal&~mask
        usable=[t for t in needed if all(t[0]!=p for p,r in A)]
        choices=min(([t for t in usable if t[2]>>i&1]
                     for i in range(15) if pending>>i&1),key=len)
        for p,r,m in choices:search(mask|m,A+[(p,r)])
    search(0,[])
    assert len(answers)=={(6,10,11,14):1,(11,12,14,15):2,
                          (2,10,11,14):1,(3,6,11,14):2}[bad]
    assert 3796 not in {u for j in bad for u in K[j-1]}
    for A in answers:
        R={**old,**{p:{r} for p,r in A}}
        assert all(3796%p not in rs for p,rs in R.items())
```

The branch rule is exact: every completion must touch the selected pending group, so some remaining phase in that completion appears among its choices. Every phase with zero mask is irrelevant in the budget-four case because three phases touch at most nine groups. The dead-offset test does not need to assume that compatible old choices exist; it fails even if both old residues are allowed simultaneously at each unchanged small prime. Compare the [charged-once dual screen](https://github.com/eliottcassidy2000/math/blob/6a9f8c5c2e71aaef3dd082f3314f7a538dfcb7e5/research/weil-gilbreath-row238-fixed643-inherited-weight-screen.md) for an opposite check: remove double counting of *covered sites*, not merely group hits.
