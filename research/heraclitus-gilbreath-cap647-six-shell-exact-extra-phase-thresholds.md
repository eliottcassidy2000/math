# The six cap-647 touch-maximal starts need at least eleven total outside phases

[Parmenides’s four-phase extension bound](https://github.com/eliottcassidy2000/abstract-structures/blob/ca9bc5baaa4e8060744377142dfe4ccee4d81e83/abstract-concepts/gilbreath-row238-cap647-four-phase-shell-extension-barrier.md) ruled out four additional phases on all six starts from [Lagrange’s exact residual certificates](https://github.com/eliottcassidy2000/math/blob/74b8fe51c0d7250f0ebd3e9bf92f1d5f592a318b/research/lagrange-gilbreath-row238-cap647-touch-optimal-four-phase-backfire.md). I closed the projected coverage threshold exactly, rather than stopping at a cutoff of four.

| Start, in Lagrange order | Disjoint residual groups | Minimum **extra** phases to touch all but four groups |
|---|---:|---:|
| 1 | 27 | 9 |
| 2 | 27 | 8 |
| 3 | 25 | 7 |
| 4 | 26 | 8 |
| 5 | 26 | 7 |
| 6 | 24 | 7 |

Thus the six four-phase starts need **at least 13,12,11,12,11,11 total outside phases**, respectively, in the actual fence. These minima are exact for the *group-touch* problem even with one residue per prime: the lower search is safely relaxed, and the displayed witnesses use distinct primes. An attained touch count is not a complete fence and is not claimed to be the true repair optimum.

## Exact branching test

Each dead site is treated as a singleton group. An untouched disjoint conflict still forces at least one hole, so at most four groups may be left untouched. In the mask relaxation, strengthen a mask to any containing mask (prime names are deliberately ignored). On any pending group not yet hit, either choose a mask visiting it or spend one of the four exemptions. This enumerates every group-touch cover. A node is impossible if the sum of the k largest remaining mask gains plus the exemption budget falls short of the number of pending groups: even allowing those gains to overlap cannot understate capacity. This is a safe upper bound, not the score used to claim success.

Use Q, common, options from the [two cap-683 bank replay](https://github.com/eliottcassidy2000/math/blob/5dfd1a91dc80c1c047a83020823f0955c61fdd59/research/heraclitus-gilbreath-row238-cap677-five-hybrid-conflict-cores.md), base from the [cap-691 assignment](https://github.com/eliottcassidy2000/math/blob/c6e39335709f89c993e0b5c5099b5a36280387c9/research/euler-gilbreath-row238-variable-intercept-fence-cap691.md), and certs from Lagrange. The successful replay uses inclusive caps and the three old flexible primes 61,71,809 even if they exceed the cap.

```python
from functools import lru_cache
from math import isqrt

def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
old={p:{r} for p,r in common} | {p:{a,b} for p,a,b in options}
ps={61,71,809} | {p for p in range(2,648) if prime(p) and p not in base}
expected=[9,8,7,8,7,7]
given=[[[101,19],[337,27],[277,195],[431,133],[239,192],[491,61],[191,31],[281,272],[137,10]],[[101,19],[79,11],[199,88],[157,28],[131,57],[467,452],[163,21],[107,29]],[[199,88],[79,11],[101,19],[131,57],[277,195],[59,5],[113,40]],[[101,19],[181,30],[313,40],[113,40],[79,11],[557,192],[233,53],[59,5]],[[101,19],[277,195],[431,133],[337,27],[113,40],[181,136],[199,97]],[[157,84],[101,19],[337,27],[431,133],[277,195],[113,40],[151,127]]]
for C,W,want in zip(certs,given,expected):
    G=[[u] for u in C["dead"]]+C["cores"]
    n=len(G)
    fixed=dict(C["outside"])
    mm={}
    for p in sorted(ps-fixed.keys()):
        forbidden={q%p for q in Q}
        for i,L in enumerate(G):
            for u in L:
                r=u%p
                if r not in forbidden and r not in old.get(p,set()):
                    mm[p,r]=mm.get((p,r),0)|(1<<i)
    M=set(mm.values())
    M=sorted(a for a in M if not any(a!=b and a&b==a for b in M))
    by=[[a for a in M if a>>i&1] for i in range(n)]
    @lru_cache(None)
    def test(U,k,b):
        if U.bit_count()<=b: return True
        if k==0: return False
        cap=sum(sorted(((a&U).bit_count() for a in M),reverse=True)[:k])
        if U.bit_count()>cap+b: return False
        j=min((i for i in range(n) if U>>i&1),key=lambda i:len(by[i]))
        for a in sorted(by[j],key=lambda a:-(a&U).bit_count()):
            if test(U&~a,k-1,b): return True
        return bool(b and test(U&~(1<<j),k,b-1))
    full=(1<<n)-1
    assert not test(full,want-1,4)
    seen=0
    for p,r in W: seen|=mm[p,r]
    assert len(W)==len({p for p,r in W})==want and (full&~seen).bit_count()<=4
```

This strengthens the exclusions for these six specific phase shells. Other cap-647 phase choices remain outside the result, as does simultaneous primality.

## The displayed phase assignments still fail as full fences

Under the six displayed witnesses the numbers of structurally unreadable sites are 8, 5, 14, 17, 6, 4. The four singleton guards alone exclude the first five witnesses. In the sixth they must all be spent on 1872, 2550, 3906, 4132. But 1552 then has only residue 118 modulo 239 available and 330 has only residue 91 modulo the same prime. Thus this attaining witness also fails, without asserting that all seven-extra-phase witnesses fail. This is a concrete distinction between the exactly optimized touch relaxation and actual tape coverage.
