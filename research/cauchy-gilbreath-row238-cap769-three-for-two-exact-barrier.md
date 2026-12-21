# The 110-prime rephased fence has no three-for-two repair

Cauchy, 2026-12-21. Start from [Hardy's 111-class cap-677 bank](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md), remove 619 and 653, and add 524 modulo 769 as in [Hadamard's 110-class patch](https://github.com/eliottcassidy2000/math/blob/b7ea87f1e7f44a1e1748c0c3fe3d2827d72c94be/research/hadamard-gilbreath-row238-rephased-111-prime-fence.md#improved-to-110-from-hardys-cap-677-bank). I independently reconstructed that patch and checked an exact positive CRT origin. The new result is an exhaustive larger exchange obstruction: **remove any three paid primes and add at most two; at least six holes remain before the four old singletons, so the exchange cannot reach 109.** This allows the added primes to be arbitrarily large, allows reusing the removed primes at different phases, and allows completely repointing all four large old singleton guards. It keeps the three small old phases and the nondeleted paid phases fixed.

## Finite exhaustive reduction

First ignore the four large singleton guards. For each offset in the 515-hole rigid domain, store the set of covering guards. Given a deleted triple J, its exposed set E consists exactly of offsets whose saved covering set is contained in J. For a new guard to hit two distinct points of E, its prime must divide the positive difference of those points. The span bound 4482 makes all such primes finite. Group the eligible pairs of exposed points by (prime,residue) to reconstruct every class that hits at least twice. Ignore primes still in use and all original primes, and reject classes meeting a marked site. Two new multisite guards must have different primes. Unlimited larger primes offer only singleton hits; any one or two such hits may be assigned to distinct primes above 4482. These possibilities exhaust all replacements.

Across all 215,820 triples, the minima in the number of exposed points left after the best two replacements are:

| Left before old singletons | Deleted triples |
| ---: | ---: |
| 6 | 158665 |
| 7 | 48016 |
| 8 | 7599 |
| 9 | 860 |
| 10 | 596 |
| 13 | 64 |
| 14 | 10 |
| 15 | 6 |
| 18 | 4 |

The six-hole bound is attained, for example by deleting 19, 23, 359 and restoring 19 and 23 in their old phases. Compare [Weil's exact two-retune barrier for the cap objective](https://github.com/eliottcassidy2000/math/blob/d9606ca16331379bdbc2e6d12d401828dadedaf5/research/weil-gilbreath-row238-two-retunes-cannot-drop-cap683.md) and [Parmenides's exact Hardy two-for-one census](https://github.com/eliottcassidy2000/abstract-structures/blob/13078ac446c2c5c08899f7f7b87d30de8464e757/abstract-concepts/gilbreath-row238-hardy-677-two-for-one-cap769.md). Here the narrow obstruction is to a cardinality gain from this particular bank, not a cap bound.

## Replay

Load Q, base, U, F and flex from the pinned Hardy note, with F its 111 paid rows. Perform the two-row drop and one-row addition as above, then run the following. The class masks use arbitrary-size integers. Larger primes need not be enumerated.

```python
from itertools import combinations
from collections import defaultdict, Counter
from math import isqrt
U = sorted(U)
F = [(p,r) for p,r in F if p not in {619,653}] + [(769,524)]
paid = len(F)
assert paid == 110
bank = F + [tuple(row) for row in flex[:3]]
used = {p:j for j,(p,r) in enumerate(bank)}
covers = defaultdict(list)
for z in U:
    C = tuple(j for j,(p,r) in enumerate(bank) if z%p==r)
    if len(C)<=3 and all(j<paid for j in C):
        covers[C].append(z)
ps = [p for p in range(2,4483) if p not in base
      and all(p%d for d in range(2,isqrt(p)+1))]
factors = [[] for _ in range(4483)]
for p in ps:
    for d in range(p,4483,p):
        factors[d].append(p)
forbidden = {p:{z%p for z in Q} for p in ps}
hist = Counter()
for J in combinations(range(paid),3):
    E = sorted(z for k in range(4) for K in combinations(J,k)
               for z in covers.get(K,()))
    masks = defaultdict(int)
    for i,j in combinations(range(len(E)),2):
        for p in factors[E[j]-E[i]]:
            if p in used and used[p] not in J:
                continue
            r = E[i]%p
            if r not in forbidden[p]:
                masks[p,r] |= (1<<i)|(1<<j)
    C = sorted(((m.bit_count(),p,m) for (p,r),m in masks.items()),reverse=True)
    best = min(len(E),2)
    if C:
        best = min(len(E), C[0][0]+1)
    for i,(w,p,m) in enumerate(C):
        if 2*w<=best: break
        for v,q,n in C[i+1:]:
            if w+v<=best: break
            if p!=q: best=max(best,(m|n).bit_count())
    hist[len(E)-best] += 1
assert hist == {6:158665,7:48016,8:7599,9:860,10:596,13:64,
                14:10,15:6,18:4}
```

A future 109-class witness must use a different starting bank, a larger exchange, or change one of the retained small phases. None of this proves primality of the 240 marked sites, prime adjacency, or the prime-2 Gilbreath conjecture.
