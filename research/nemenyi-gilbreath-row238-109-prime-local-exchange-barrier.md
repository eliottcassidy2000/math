# The 109-prime fence also resists two-for-one and three-for-two exchanges

Take the [109-class rephased fence](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md), keeping the three small old phases fixed at 61, 71 and 809. The unrestricted replacement prime size does not buy an additional small exchange:

| Deleted paid classes | Replacement classes | Deletion sets checked | Minimum holes remaining before the four old singleton guards |
|---:|---:|---:|---:|
| 2 | 1 | 5,886 | 6 |
| 3 | 2 | 209,934 | 6 |
| 4, each with just two private holes | 3 | 66,045 | 6 |
| 4, each with at most three private holes | 3 | 971,635 | 6 |

The first two rows allow every paid deletion set of that size. The third and fourth restrict deletions to respectively the 37 and 71 paid classes with that private-hole count; a private hole is one not covered by any other paid or small old class. A reuse of a deleted prime is allowed, with any admissible phase. Both minima in the first two rows are attained by leaving the two private holes 1488 and 3778 of class 114 mod 229 uncovered, along with the four previously uncovered holes. The third minimum is attained with class 84 mod 409 omitted, leaving its two private holes 1720 and 2538. The fourth is attained with class 114 mod 229 omitted. In particular, any four-for-three improvement with these phases must delete at least one class with four or more private holes. Thus a 108-class solution either needs a different starting fence or a move outside these neighborhoods. This is not a global cardinality lower bound.

## Exact finite reduction and replay

Use Q, base, F, flex, U and prime from the pinned 109 certificate (U is the rigid-hole set). Remove the four old singleton phases during the scan so they can be reassigned. After deletions the only relevant sites are holes for which **all** previous covering rows were deleted. For any two of those holes the odd prime of a common residue class divides half their difference. Enumerating the prime factors therefore finds every multisite replacement, no matter the allowed prime cap. Singleton replacements can come from any distinct fresh primes exceeding the window. The replacement test maximizes the size of a literal union and allows at most one class per prime.

```python
from itertools import combinations
from functools import lru_cache

primes = [p for p in range(3,2242,2) if prime(p)]
@lru_cache(None)
def factors(n):
    return tuple(p for p in primes if n % p == 0)
forbidden = {p:{q%p for q in Q} for p in primes}
paid={p:j for j,(p,r) in enumerate(F)}
masks={u:sum(1<<j for j,(p,r) in enumerate(F) if u%p==r)
       for u in sorted(U) if all(u%p!=r for p,r in flex[:3])}
priv=[sum(M==(1<<j) for M in masks.values()) for j in range(len(F))]

def best(h,deleted,k):
    options={}
    for j,v in enumerate(h):
        for i in range(j):
            u=h[i]
            for p in factors(abs(v-u)//2):
                if p in base or (p in paid and not (deleted>>paid[p])&1):
                    continue
                r=u%p
                if r not in forbidden[p]:
                    options[p,r]=options.get((p,r),0)|(1<<i)|(1<<j)
    opts=sorted(((s.bit_count(),p,s) for (p,r),s in options.items()),
                reverse=True)
    hit=0
    def search(start,used,mask):
        nonlocal hit
        remaining=k-len(used)
        cov=mask.bit_count()
        hit=max(hit,min(len(h),cov+remaining))
        if not remaining: return
        for j in range(start,len(opts)):
            count,p,s=opts[j]
            if cov+remaining*count<=hit: break
            if p in used: continue
            if (s&~mask).bit_count()<2: continue
            search(j+1,used|{p},mask|s)
    search(0,set(),0)
    return len(h)-hit

for n,eligible,count in (
    (2,range(109),5886),
    (3,range(109),209934),
    (4,[j for j in range(109) if priv[j]==2],66045),
    (4,[j for j in range(109) if priv[j]<=3],971635),
):
    least,seen=10**9,0
    for js in combinations(eligible,n):
        D=sum(1<<j for j in js)
        h=[u for u,M in masks.items() if M&~D==0]
        least=min(least,best(h,D,n-1))
        seen+=1
    assert (seen,least)==(count,6)
```

Skipping a candidate adding fewer than two uncovered sites is safe: replace it by a fresh singleton on that site, or omit it if it adds none. The upper-bound pruning uses the decreasing order of the candidate sizes and cannot hide a better union.
