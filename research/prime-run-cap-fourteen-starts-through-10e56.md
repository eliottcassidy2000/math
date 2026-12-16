# A finite-height upper bound for prime runs with gap cap 14

The [cap-14 census](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md) leaves 66 normalized 253-site patterns. **No 253-prime run with all gaps at most 14 starts at or below 10^56.** In that range the actual upper bound is 252. The result concerns actual starting primes, not just wheel realizations. The global unconditional ceiling remains 253, and Dickson would make that global ceiling sharp.

## The start sieve as two ordered lists

For each template W, let F_p={−t mod p:t∈W}, the forbidden starts. Every prime p≤89 has exactly one residue outside F_p; CRT gives one address a(W) modulo M=89#. There are 66 distinct addresses. The minimum nonnegative one is 45448258606684412545832679031163.

Write the start as a+Mk. Let A and B be coprime products of further selected primes. Write k≡Bu+Av (mod AB), 0≤u<A and 0≤v<B. At primes dividing A, the allowed u depend only on a+MBu; analogously the primes dividing B restrict v through a+MAv. The two lists are constructed by independent CRT lifts. The final join retains only Bu+Av in [0,L] or [AB,AB+L], where L=floor((X−a)/M) and X is the proposed upper bound. This is complete when 0≤L<AB: the two raw summands cannot add to 2AB, so there is no third interval. Binary search on the sorted right list makes the join output-sensitive rather than quadratic. Each joined k is then tested at the remaining primes; a hit certifies that a named site is composite. Keep the template name through every step.

Small-start exception: actual 253-prime runs starting at or below 424 are already excluded by the direct finite prime check in the cap-14 census. For starts above 424, a real 253-run is admissible by that same census, and every sieving prime used in the certificate is strictly smaller than every named site. Thus no divisibility rejection mistakes a sieving prime for a composite.

## Automatic local guards

A missing offset t between 0 and D, or within 14 of either endpoint, can be inserted without increasing the maximum gap. Since 253 is the admissible ceiling, some p≤254 must cover its last missing class upon the insertion. Such a prime guards a missing offset whenever t occupies that last class: making all the marked integers prime above the small-prime cutoff forces the offset divisible by p. This is the [automatic guard argument](https://github.com/eliottcassidy2000/math/blob/ce9bb71bc66c75b5e8ab8c173350a9120d895713/research/prime-run-extremal-admissibility-automatic-interior-guards.md), quantified here for every cap-14 extremizer.

For interior offsets, the smallest sufficient prime cutoff is 79 for 18 templates and 89 for 48. For the 28 exterior offsets it is 29 for 52 templates, 71 for two, and 89 for twelve. The minimum number of distinct guard primes covering all interior omissions is 20 for 16 templates, 21 for 42, and 22 for eight. A guard prime with a site covered by no other prime is mandatory. Their union leaves no hole in 64 templates; in the other two it leaves exactly one hole, so exactly one additional guard is necessary. This avoids solving a general set-cover optimization.

## Replay

Obtain the list winners from the linked cap-14 census. The following uses only modular arithmetic on exact integers. Prime generation can be replaced by the prime list in the earlier replay.

```python
from bisect import bisect_left
from collections import Counter
from math import prod, isqrt

Q=[p for p in range(2,192)
   if all(p%d for d in range(2,isqrt(p)+1))]
G=(101,103,107,113,137,139)
J=(97,109,127,131,149,157)
A,B=prod(G),prod(J)
M=prod(p for p in Q if p<=89)
X=10**56
cuts=Counter()
residues=set()

def lift(values, step, p, residues):
    iv=pow(step,-1,p)
    return [x+step*((r-x)*iv%p) for x in values for r in residues]

for W in winners:
    missing={p:set(range(p)) - {(-t)%p for t in W} for p in Q}
    a,m=0,1
    for p in Q:
        if p>89: break
        assert len(missing[p])==1
        a,=lift([a],m,p,missing[p])
        m*=p
    assert m==M and a>424
    residues.add(a)
    def bank(group,factor):
        v,m=[0],1
        for p in group:
            inv=pow(M*factor,-1,p)
            allowed=[(r-a)*inv%p for r in missing[p]]
            v=lift(v,m,p,allowed)
            m*=p
        return sorted(factor*z for z in v)
    U,V=bank(G,B),bank(J,A)
    L=(X-a)//M
    assert 0<=L<A*B
    tail=[(p,missing[p],a%p,M%p) for p in Q
          if p>89 and p not in G and p not in J]
    for u in U:
        for carry in (0,A*B):
            l,r=carry-u,carry-u+L
            j=bisect_left(V,l)
            while j<len(V) and V[j]<=r:
                k=u+V[j]-carry
                for p,S,ap,mp in tail:
                    if (ap+mp*(k%p))%p not in S:
                        cuts[p]+=1
                        break
                else:
                    raise AssertionError((a,k))
                j+=1

assert len(residues)==66 and min(residues)==45448258606684412545832679031163
assert cuts=={151:3583593,163:342686,167:37273,173:4493,179:511,181:63,191:5}
assert sum(cuts.values())==3968624
```

The simpler ascending CRT lift through prime 163 independently rules out every start through 10^50: after prime 131 there are 182108 template/start pairs, then 11426, 812, 50, 6, 1 and 0 after 137, 139, 149, 151, 157 and 163. The larger bound uses the split join to avoid storing the Cartesian product. Neither range proves nonattainment above its cutoff.
