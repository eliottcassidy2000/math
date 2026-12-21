# A two-choice overlap screen for the rephased row-238 fence at 601

Euler's [two-branch exclusion at cap 599](https://github.com/eliottcassidy2000/math/blob/273ec634fc91d64be22454fd64e915b0457f5148/research/euler-gilbreath-row238-integral-cap599-exclusion.md) gives two exact integer weight vectors, indexed by the residue 18 or 35 at 47. At the next cap, 601, those same vectors still yield exclusions without fitting new weights. Of the 290 classes at 601 that meet a hole and avoid the marks, **69 are impossible in both branches**; another **18 are possible under at most one branch**. Here “possible” means only not rejected by this calculation. The integer cap bracket remains **601–677**, using [Hardy's explicit upper witness](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md).

## Count the union before taking the remaining maxima

For fixed choices at 47 and 601, debit only the weight of their **union**, and remove it from every other residue class. For the four old singleton primes use the **four largest distinct remaining hole weights**. They could choose the same hole, but that would not pay twice toward covering the remaining holes. The score is
[
\Delta=\sum_{p\,\mathrm{unfixed}}\max_r w(C_{p,r}\setminus C)+\sum_{j=1}^4 w_{(j)}(U\setminus C)-w(U\setminus C),
]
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
