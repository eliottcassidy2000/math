# Thirteen-site cyclic minimum banks: 2,218 banks, and a genuinely non-Steiner one

Use the [exact minimum-bank dictionary](https://github.com/eliottcassidy2000/math/blob/98ba12b63aef7b18ad81b2fac58eb1a96f99295b/research/lagrange-hidden-pairs-thirteen-all-minimum-banks-design-dictionary.md): nonnegative triple weights on thirteen labels, pair-sums 4, four-set sums ≤4, six-set sums ≥3. This converts to an optimal 12,064-query bank. The archive comparison is the move from a marked cyclic chart to affine relabeling and finally to unmarked structure, as in the [Paley/Golay triangle register discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797102336822739). They share a difference-orbit computation, not a code equivalence.

For a fixed translation on Z/13 all triple orbits have full length. There are 22. The six rows of the pair-sum equation are the six unoriented modular differences. For each starter, the row entry is the number of that difference among its three pairs: translation reaches each pair in that difference orbit once per occurrence. The orbit weights sum to 8, by summing the six equations. Testing one representative for each orbit of four- and six-sets is necessary and sufficient.

Exact enumeration: 2,668 pair-balanced choices; 2,312 after four-sets; **2,218** after six-sets. These form **202 affine equivalence classes**, for the subgroup x→ax+b, not necessarily 202 classes under arbitrary permutations. Only five labeled cyclic banks decompose into four *cyclic* Steiner systems.

More strongly, the bank with translate-orbit starters
```
(0,1,9):1   (0,1,10):2  (0,1,11):1
(0,2,7):1   (0,2,8):2   (0,3,9):1
```
cannot decompose into four Steiner systems **even if the summands need not be cyclic**. Enumerate exact covers of the 78 pairs by supported triples, choosing the least uncovered pair among those with the smallest number of available triples. Only two Steiner systems occur, both cyclic: the starters (0,1,10) paired with (0,2,7) or (0,2,8). Neither contains (0,1,9), which has positive weight in the bank. This is an actual example beyond the Steiner-sum family, not just a dimension comparison.

## Replay

```python
from itertools import combinations, combinations_with_replacement
from collections import Counter

V=range(13)
def orbit(T):
    return sorted(tuple(sorted((x+a)%13 for x in T)) for a in V)
def canon(T):
    return orbit(T)[0]
P=list(combinations(V,2))
T=sorted(set(map(canon,combinations(V,3))))
O=list(map(orbit,T))
ds=[]
for t in T:
    a=Counter(min(y-x,13-(y-x)) for x,y in combinations(t,2))
    ds.append(tuple(a[i] for i in range(1,7)))

def rows(k):
    return [tuple(sum(set(t)<=s for t in o) for o in O)
            for s in map(set,sorted(set(map(canon,combinations(V,k)))))]
C4,C6=rows(4),rows(6)
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
def enum(i,r,pre):
    if i==len(T):
        if not any(r): yield pre
        return
    d=ds[i]
    for x in range(1+min(v//w for v,w in zip(r,d) if w)):
        yield from enum(i+1,tuple(v-x*w for v,w in zip(r,d)),pre+(x,))
raw=list(enum(0,(4,)*6,()))
mid=[a for a in raw if all(dot(a,b)<=4 for b in C4)]
good=[a for a in mid if all(dot(a,b)>=3 for b in C6)]
assert (len(T),len(C4),len(C6),len(raw),len(mid),len(good))==(22,55,132,2668,2312,2218)
inv={t:i for i,t in enumerate(T)}
perm=[[inv[canon(tuple(x*m%13 for x in t))] for t in T] for m in range(1,13)]
assert len({min(tuple(a[i] for i in p) for p in perm) for a in good})==202
sts=list(enum(0,(1,)*6,()))
decomp={tuple(map(sum,zip(*u))) for u in combinations_with_replacement(sts,4)}
assert len(decomp.intersection(good))==5

weights={(0,1,9):1,(0,1,10):2,(0,1,11):1,(0,2,7):1,(0,2,8):2,(0,3,9):1}
assert tuple(weights.get(canon(t),0) for t in T) in good
Q=[t for q in weights for t in orbit(q)]
U=[frozenset(combinations(t,2)) for t in Q]
by={p:[i for i,u in enumerate(U) if p in u] for p in P}
def covers(R):
    if not R:
        yield ()
        return
    A=min(([i for i in by[p] if U[i]<=R] for p in sorted(R)),key=len)
    for i in A:
        for seq in covers(R-U[i]): yield (i,)+seq
A=list(covers(frozenset(P)))
assert len(A)==2
assert {frozenset(canon(Q[i]) for i in a) for a in A}=={
    frozenset({(0,1,10),(0,2,7)}),frozenset({(0,1,10),(0,2,8)})}
```

The cyclic count uses one fixed marking by Z/13; the witness against Steiner decomposition does not assume cyclicity of possible summands.
