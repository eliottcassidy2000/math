# Exact three-for-two barrier for one 110-paid row-238 fence

[Shannon's 109-paid witness](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md) comes from a different starting bank. The [Hardy–Hadamard 110-paid bank](https://github.com/eliottcassidy2000/math/blob/b7ea87f1e7f44a1e1748c0c3fe3d2827d72c94be/research/hadamard-gilbreath-row238-rephased-111-prime-fence.md#improved-to-110-from-hardys-cap-677-bank) cannot make the same size of exchange. Delete any three paid rows and insert up to two rows at unrestricted prime cap, keeping the three small old phases fixed and allowing the four large old singletons to move: **at least six holes remain before the singletons**, so even five movable singletons would not suffice. This complements Hardy's two-for-one obstruction. This is a neighborhood theorem, not a global cardinality bound.

## Exact replay

Initialize Q, x, rigid, base, F, flex from the cited 110-paid certificate. A remaining hole is uncovered by the rigid or first three flexible rows, and its original paid covering index set is contained in the deleted triple. A replacement covering ≥2 of the remaining holes has prime divisor of their nonzero difference; those differences are even and ≤4482, so no odd divisor prime >2241 needs a loop. Two genuinely single-hole replacements cover at most two holes; one with a multi-hole replacement covers at most its count plus one. These upper bounds suffice for exclusion. For exact attainment, remove 359 as well as 19 and 23 and then restore 19 and 23 unchanged. The two extra holes in addition to the old four are 906 and 3778.

```python
from collections import defaultdict, Counter
from itertools import combinations
U = [d for d in range(0,4483,2) if d not in Q
     and all((x+d)%p for p in rigid)
     and all(d%p!=r for p,r in flex[:3])]
paid = {p:i for i,(p,r) in enumerate(F)}
ps = [p for p in range(3,2242,2) if p not in base
      and all(p % q for q in range(2,1+int(p**.5)))]
forbidden = {p:{q%p for q in Q} for p in ps}
divs = {d:[p for p in ps if d%p==0] for d in range(2,4483,2)}
g = defaultdict(list)
for d in U:
    I = tuple(i for i,(p,r) in enumerate(F) if d%p==r)
    if len(I)<=3: g[I].append(d)
best = len(U)
hist = Counter()
for S in combinations(range(110),3):
    R = sum((g[I] for t in range(4) for I in combinations(S,t)),[])
    hist[len(R)] += 1
    cover = defaultdict(int)
    for (i,a),(j,b) in combinations(enumerate(R),2):
        for p in divs[abs(a-b)]:
            r = a%p
            if (p not in paid or paid[p] in S) and r not in forbidden[p]:
                cover[p,r] |= (1<<i)|(1<<j)
    opts = [(p,b,b.bit_count()) for (p,r),b in cover.items()]
    ub = max([2]+[n+1 for p,b,n in opts])
    for (p,b,n),(q,c,m) in combinations(opts,2):
        if p!=q and n+m>ub:
            ub=max(ub,(b|c).bit_count())
    best=min(best,len(R)-ub)
assert sum(hist.values()) == 215820
assert min(hist)==10 and max(hist)==61 and hist[10]==9102
assert best==6
```

The finite reduction is the key distinction: deleting a row removes only its *exclusive* coverage relative to all retained rows, and a new residue must use a single prime coherently across those holes. It is not enough to compare row weights. The cap objective and prime realization are separate questions.
