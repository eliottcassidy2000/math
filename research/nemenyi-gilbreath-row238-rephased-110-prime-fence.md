# A rephased row-238 fence with 110 added primes

The [111-prime cap-677 construction](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md) has a two-for-one repair. It reduces the unrestricted cardinality upper bound to **110**, at prime cap **769**. Keep the 677 bank for the separate cap objective; this does not improve its cap.

Remove the new assignments (619,105) and (653,477), and add (769,524). Move the two old singleton guards at offsets 2062 and 3600 to 4438 and 3742, respectively. The old interlopers 2062 and 3600 differ by 1538=2·769 and both land in the new class 524. The freed singleton guards protect the two private offsets lost on removing the old new-prime classes. The other two old singleton targets, 558 and 4408, remain unchanged.

## Exact replay

Use Q, base, rigid, x, prime and F from the pinned cap-677 note and its pinned source. No stochastic optimization or CRT assumptions are used in this verifier.

```python
F = [row for row in F if row[0] not in (619,653)] + [[769,524]]
flex = [[61,59],[71,37],[809,257],[5897,558],
        [2628827,4438],[2702879,3742],[63968039,4408]]
U = {d for d in range(0,4483,2)
     if d not in Q and all((x+d)%p for p in rigid)}
assert len(U)==515 and len(Q)==240
assert len(F)==110 and max(p for p,r in F)==769
assert len({p for p,r in F+flex})==len(F+flex)
assert all(prime(p) and p not in base for p,r in F)
assert {p for p,r in flex}==base-set(rigid)-{2}
assert all(0<=r<p and all(q%p!=r for q in Q) for p,r in F+flex)
assert {u for u in U if all(u%p!=r for p,r in F+flex[:3])} == {558,3742,4408,4438}
assert all(any(u%p==r for p,r in F+flex) for u in U)

v,P=0,1
for p,s in [(2,1)]+[(p,x%p) for p in rigid]+[(p,(-r)%p) for p,r in F+flex]:
    v+=P*((s-v)*pow(P,-1,p)%p)
    P*=p
ps=base|{p for p,r in F}
assert 0<v<P and len(str(v))==308 and len(str(P))==309
assert v>max(ps)
assert all(all((v+q)%p for p in ps) for q in Q)
assert all(any((v+d)%p==0 for p in ps) for d in range(4483) if d not in Q)
```

This is an integer fence: it forces the named interlopers composite and leaves the marks admissible. It does not assert that all marked offsets are simultaneously prime.

## Exhaustive three-for-two obstruction for this bank

Keeping the three small old phases fixed at 61, 71, 809, the 110-prime bank cannot be reduced by deleting at most three paid classes and inserting strictly fewer. The best possible repair after either two deletions/one insertion or three deletions/two insertions still leaves **six** holes to the four free singleton guards. This permits reusing a deleted prime at a different phase and permits arbitrarily large fresh primes. It does not exclude starting from another bank.

Only holes whose last covering class was deleted enter a repair. A new class hitting at least two of them must have its odd prime divide half their difference, so the multipoint candidates form a finite list for each deletion. A fresh prime larger than 4,482 supplies a singleton at any remaining offset. Distinct replacement primes are required, and coverage is the literal union, not a sum of class sizes.

The exact integer replay below enumerates 5,995 pairs and 215,820 triples. A single deletion needs no separate search: a one-deletion feasible reduction would also give a two-for-one reduction by deleting and reinserting any other class unchanged.

```python
from itertools import combinations
from collections import Counter
from functools import lru_cache

@lru_cache(None)
def factors(n):
    return tuple(p for p in primes if n % p == 0)

primes = [p for p in range(3,2242,2) if prime(p)]
forbidden = {p:{q%p for q in Q} for p in primes}
# Here F is the verified 110-class list above, not the parent list.
U=sorted(U)
masks = {u: sum(1<<i for i,(p,r) in enumerate(F) if u%p==r)
         for u in U if all(u%p!=r for p,r in flex[:3])}
paid={p:i for i,(p,r) in enumerate(F)}

def left(h,deleted,k):
    candidates={}
    for j,v in enumerate(h):
        for i in range(j):
            u=h[i]
            for p in factors((v-u)//2):
                if p in base or (p in paid and not (deleted>>paid[p])&1):
                    continue
                r=u%p
                if r not in forbidden[p]:
                    candidates[p,r] = candidates.get((p,r),0) | (1<<i) | (1<<j)
    bank=sorted(((s.bit_count(),p,s) for (p,r),s in candidates.items()),
                reverse=True)
    hit=min(len(h),k)
    if bank:
        hit=max(hit,min(len(h),bank[0][0]+k-1))
    if k==2:
        for i,(a,p,s) in enumerate(bank):
            if 2*a<=hit: break
            for b,q,t in bank[i+1:]:
                if a+b<=hit: break
                if p!=q: hit=max(hit,(s|t).bit_count())
    return len(h)-hit

for n,expected in ((2,5995),(3,215820)):
    hist=Counter()
    for js in combinations(range(len(F)),n):
        D=sum(1<<i for i in js)
        h=[u for u,M in masks.items() if M&~D==0]
        hist[left(h,D,n-1)]+=1
    assert sum(hist.values())==expected
    assert min(hist)==6
    assert hist[6]==(3510 if n==2 else 158665)
```

In particular, switching to a different starting bank is meaningful, not cosmetic: this barrier does not apply to the [109-prime exchange from the separate 683 bank](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md).
