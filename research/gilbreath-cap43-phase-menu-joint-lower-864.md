# Joint menu search raises the cap-43 lower bound to 864

The [individual-menu bound 576](https://github.com/eliottcassidy2000/math/blob/5a5f5b4ba799dfdd00502c453d5d3205333cb415/research/gilbreath-cap43-common-primes-phase-product-lower-bound.md) and [Euler's 3888 witness](https://github.com/eliottcassidy2000/math/blob/d40931ff94306e53ebf4329cbb056c26a4613dc9/research/gilbreath-cap43-phase-menu-upper-3888.md) concern the 128 optional-hole words at palette (1152,1158), with seven common names chosen from primes <=43. The lower bound improves to 864. This neither establishes the minimum nor concerns the background holes or the Dickson step.

Every feasible length vector is componentwise at least (4,3,3,2,2,2,2) after permuting components, because the sixth hole in the all-A word needs an extra phase at a prime with individual minimum two. The only possible products below 864 are consequently 576, 720, 768: relative to 576, only a single 4→5 or 3→4 increase is possible below the threshold.

In the all-A word each of the seven named primes must guard exactly one hole. Enumerate those prime-to-hole matchings; each picks one mandatory residue at every prime. From the individual hitting-set constraints of the earlier note enumerate all menus of each proposed length containing that mandatory residue. Any residue never extendible in any word can be omitted: it is not part of any working vector. Finally check these menus jointly against the other 127 words. At cutoff 850 (equivalent here to testing products below 864) the two banks each have 60 affordable all-A matchings and 204 pairs consisting of such a matching and a length vector. The total tested joint menu tuples, with duplicates across matchings counted, are 8,826 and 278,250, respectively. None works.

## Replay of the finite enumeration

Reuse the arrays W and E built by the [576 replay](https://github.com/eliottcassidy2000/math/blob/5a5f5b4ba799dfdd00502c453d5d3205333cb415/research/gilbreath-cap43-common-primes-phase-product-lower-bound.md). W[w][i][r] is the coverage mask (−1 means illegal); E[i] is the list of masks of extendible residues for prime i, one per word. Run this within the loop over either bank, after constructing W and E (the independent opt tests may be omitted).
```python
from itertools import product
from functools import lru_cache
from math import prod
V=[]
U=[]
for E0 in E:
    F=sorted(set(E0), key=lambda x:(x.bit_count(),x))
    V.append([r for i,r in enumerate(F) if not any(r&z==z for z in F[:i])])
    u=0
    for r in F: u|=r
    U.append(u)
@lru_cache(None)
def menus(i,r,L):
    first=1<<r
    seen=set()
    out=set()
    def visit(m):
        if m in seen: return
        seen.add(m)
        n=m.bit_count()
        z=next((z for z in V[i] if not z&m),None)
        if n==L:
            if z is None: out.add(m)
            return
        choices = U[i]&~m if z is None else z
        while choices:
            g=choices&-choices
            choices^=g
            visit(m|g)
    visit(first)
    return out
def match(i,z,R):
    if i==7:
        if z==127: yield R
        return
    for r,m in enumerate(W[0][i]):
        if m>0 and not z&m: yield from match(i+1,z|m,(*R,r))
def lens(L,j=0,A=(),q=1):
    if j==7:
        yield A
        return
    tail=prod(L[j+1:])
    for h in range(L[j],850//(q*tail)+1):
        yield from lens(L,j+1,(*A,h),q*h)
def works(Q):
    for w in [127,*range(1,127)]:
        Z={0}
        for i,m in enumerate(Q):
            X={c for r,c in enumerate(W[w][i]) if c>=0 and (m>>r)&1}
            Z={a|b for a in Z for b in X}
            if not Z: return False
        if 127 not in Z: return False
    return True
stats=[0,0,0]
for R in match(0,0,()):
    L=[next(h for h in range(1,P[i]+1) if menus(i,r,h)) for i,r in enumerate(R)]
    if prod(L)>850: continue
    stats[0]+=1
    for A in lens(L):
        stats[1]+=1
        for Q in product(*(menus(i,r,h) for i,(r,h) in enumerate(zip(R,A)))):
            stats[2]+=1
            assert not works(Q)
assert stats == ([60,204,8826] if P[0]==13 else [60,204,278250])
```
Here the position of the all-A guard supplies a common boundary condition. Only after that condition is fixed can the independent phase minima be used to bound the size of a joint menu search.
