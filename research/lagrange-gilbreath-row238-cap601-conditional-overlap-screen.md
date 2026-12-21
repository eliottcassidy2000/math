# Shared-offset cuts at the first unexcluded row-238 fence caps

Euler's [two-branch exclusion at cap 599](https://github.com/eliottcassidy2000/math/blob/273ec634fc91d64be22454fd64e915b0457f5148/research/euler-gilbreath-row238-integral-cap599-exclusion.md) gives two exact integer weight vectors, indexed by the residue 18 or 35 at 47. At the next cap, 601, those same vectors still yield exclusions without fitting new weights. Of the 290 classes at 601 that meet a hole and avoid the marks, **69 are impossible in both branches**; another **18 are possible under at most one branch**. Here “possible” means only not rejected by this calculation. At the time of that test, the integer cap bracket was **601–677**, using [Hardy's explicit upper witness](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md).

## Count the union before taking the remaining maxima

For fixed choices at 47 and 601, debit only the weight of their **union**, and remove it from every other residue class. For the four old singleton primes use the **four largest distinct remaining hole weights**. They could choose the same hole, but that would not pay twice toward covering the remaining holes. The score is
$
\Delta=\sum_{p\,\mathrm{unfixed}}\max_r w(C_{p,r}\setminus C)+\sum_{j=1}^4 w_{(j)}(U\setminus C)-w(U\setminus C),
$
where the unfixed sum excludes the four singleton channels and (C) is the fixed union. Negative score rejects the specified pair. This is the same named-gluing distinction as the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): a certificate on the overlap uses the same physical offset in both charts. It is not a new unconditional cover bound.

| Class at 47 | Rejected choices at 601 | Surviving choices | Min/max score |
|---|---:|---:|---:|
| 18 | 79 | 211 | −143 / 4994 |
| 35 | 77 | 213 | −123 / 5802 |

There are 203 classes not rejected in either branch, 8 only in the 18 branch, 10 only in the 35 branch, and 69 in neither. In a cap-601 fence the residue at 601 must hit a hole: otherwise deleting it would contradict Euler's cap-599 exclusion.

## Integer replay

Append to Euler's pinned verifier so that `U,Q,base,prime,W` are defined. The loops recompute the exact screen; no fitting or numerical tolerance is used.

```python
from collections import defaultdict, Counter

def classes(p):
    forbidden={q%p for q in Q}
    D=defaultdict(set)
    for i,d in enumerate(U):
        if d%p not in forbidden:
            D[d%p].add(i)
    return dict(D)

P=[p for p in range(2,601) if prime(p) and p not in base and p !=47]
P += [61,71,809]
remaining=[list(classes(p).values()) for p in P]
all_holes=set(range(len(U)))
choices=classes(601)
fixed=classes(47)
D={}
for r,w in W.items():
    D[r]={}
    for t,A in choices.items():
        E=all_holes-(A|fixed[r])
        lhs=sum(max((sum(w[i] for i in B&E) for B in rows),default=0)
                for rows in remaining)
        lhs+=sum(sorted((w[i] for i in E),reverse=True)[:4])
        D[r][t]=lhs-sum(w[i] for i in E)
assert len(choices)==290
assert (min(D[18].values()),max(D[18].values()))==(-143,4994)
assert (min(D[35].values()),max(D[35].values()))==(-123,5802)
assert Counter((D[18][t]>=0,D[35][t]>=0) for t in choices)=={
    (True,True):203,(True,False):8,(False,True):10,(False,False):69
}
```

This cuts candidate residue pairs for the finite composite fence. It neither excludes cap 601 nor proves that the marked sites are simultaneously prime.

## Carrying the nine published leaves one prime further

[Littlewood's subsequent exact proof](https://github.com/eliottcassidy2000/math/blob/c0b6fa542aebd0759d25ee74675cb6a3c4807f9f/research/littlewood-gilbreath-row238-nine-leaf-integral-cap-cuts.md) fully excludes 601 rephased and 631 fixed. Reuse its leaf weights but pay the forced positive classes and the new class as one union, respecting the negative bans. The classes at the new prime must hit a hole, since otherwise the already-excluded smaller cap would suffice. Union the survivors across leaves:

| Mode | New cap | Classes hitting holes | Survivors in the ordered leaves | Union of survivors | Excluded in every leaf |
|---|---:|---:|---|---:|---:|
| Rephased | 607 | 304 | 175, 135, 220, 213, 202 | 230 | 74 |
| Fixed | 641 | 299 | 225, 214, 205, 220 | 229 | 70 |

These are necessary phase restrictions, not exclusions of 607 or 641. The nine cap vectors also fail to exclude 96 paid classes without a cap, even when positive branches count toward the budget and covers are evaluated on the residual holes. For that objective weights need refitting.

### Replay of the transfer

Use Littlewood's pinned JSON and its `prime` function. A 'yes' class may be credited in full: adding it if it was unused cannot weaken a feasible cover and doesn't violate the cap objective. A 'no' class is forbidden. Large old singleton guards are treated as four distinct remaining holes.

```python
def next_cap(D,c,new):
    Q,base,x,rigid = set(D['Q']),set(D['base']),D['x'],D['rigid']
    v=c['rephased']
    U=[u for u in range(0,4483,2) if u not in Q
       and all((x+u)%p for p in (rigid if v else base))]
    G={}
    P={p for p in range(2,new+1) if prime(p) and p not in base}
    if v: P|={61,71,809}
    for p in P:
        G[p]={}
        bad={q%p for q in Q}
        for i,u in enumerate(U):
            if u%p not in bad:
                G[p].setdefault(u%p,set()).add(i)
    counts,union=[],set()
    def walk(t,yes,no):
        if 'w' not in t:
            p,r=t['p'],t['r']
            walk(t['no'],yes,no|{(p,r)})
            walk(t['yes'],{**yes,p:r},no)
            return
        w=t['w']
        if isinstance(w,str):
            step=t['step']
            w=[int(w[i:i+step],36) for i in range(0,len(w),step)]
        fixed=set().union(*(G[p].get(r,set()) for p,r in yes.items()))
        S=set()
        for r,A in G[new].items():
            E=set(range(len(U)))-(fixed|A)
            demand=sum(w[i] for i in E)
            supply=sum(max((sum(w[i] for i in B&E) for s,B in G[p].items()
                            if (p,s) not in no),default=0)
                       for p in P-{new}-yes.keys())
            if v: supply+=sum(sorted((w[i] for i in E),reverse=True)[:4])
            if supply>=demand: S.add(r)
        counts.append(len(S))
        union.update(S)
    walk(c['tree'],{},set())
    return len(G[new]),counts,len(union)
assert next_cap(D,D['cases'][0],607)==(304,[175,135,220,213,202],230)
assert next_cap(D,D['cases'][1],641)==(299,[225,214,205,220],229)
```
