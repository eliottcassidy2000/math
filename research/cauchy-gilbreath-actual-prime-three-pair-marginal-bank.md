# An actual-prime Gilbreath cube invisible to any two named gaps

Extend the [three-pair test](https://github.com/eliottcassidy2000/math/blob/db8a8fb93ba79b318972996d27b1647d70092a85/research/euclid-gilbreath-seven-switch-marginal-obstruction.md), not the original prime-2 wall. The palette is ordinary prime gaps 12 and 18; each pair consists of one of each and the terminal gap is 12. Bit j records whether 18 comes first in pair j, with j=0 the first pair. Pascal row six has nonzero bits at indices 0,2,4,6, so the apex is 6 times the parity of the three switch bits. The first fold restricts values to 0 or 6, so this XOR formula is exact over the integers.

## Unconditional two-site trade

**All eight masks now have actual consecutive-prime representatives.** The missing mask 7 starts at 1,377,921,899. Trial division of every integer in its 102-wide interval gives precisely these primes: 1377921899, 1377921917, 1377921929, 1377921947, 1377921959, 1377921977, 1377921989, 1377922001. Its apex is 6. The even-parity masks 0, 3, 5, 6 all have apex 0; the odd-parity masks 1, 2, 4, 7 all have apex 6. Any two named gaps constrain at most two switch bits and therefore see the same empirical distribution across the two four-window banks. Two gaps within the same adjacent pair are allowed. The fixed tail, unordered pair records, and pair-boundary offsets also agree. The starts need not share a prescribed external residue phase. Four windows per bank are necessary because vanishing two-bit marginals leaves only the full parity direction.

The one-billion census left mask 7 missing. For that mask use offsets (0,18,30,48,60,78,90,102). Modulo the product 9,699,690 of primes through 19, keep exactly the 15,840 residues where no target is zero modulo those primes. Inspect the retained starts above one billion in increasing order. Trial division first checks the designated sites; then reject any extra prime in the interval. The first success was candidate 617,166 among these starts; it was the 22nd one with all eight designated sites prime.

## The smaller one-site trade

Masks 0 and 5 have apex zero; masks 1 and 4 have apex six. Each side contains the same multiset of values at **every individual named gap position**, in addition to their fixed pair boundaries and common palette. The first and third switches vary on a square while the middle one is fixed. This compares two banks of genuine consecutive-prime blocks, not just two individual blocks with equal unordered pairs. It proves failure of the one-site marginal certificate even on actual primes.

## Exact finite census

Below one billion there are 85 depth-six windows in this test over 17 palette-and-tail choices. The palette (12,18,12) has masks 0 through 6, missing just mask 7; no other palette-and-tail has more than five distinct masks. No depth-14 seven-pair window of this particular repeated-palette form occurs in the same range. The sieve visits 50,847,534 primes, starting its gap scan at 3. For each terminal prime retain its last fifteen gaps; compare unordered pairs and the final gap. A straightforward replay is:

```python
from math import isqrt
from collections import defaultdict, deque
N=10**9
def windows(N):
    a=bytearray((N+1)//2)
    for p in range(3,isqrt(N)+1,2):
        if not a[p//2]:
            j=p*p//2
            a[j::p]=b'\x01'*((len(a)-1-j)//p+1)
    last=3
    g=deque(maxlen=15)
    yield_count=2
    for i in range(2,len(a)):
        if a[i]: continue
        p=2*i+1; yield_count+=1
        g.append(p-last); last=p
        for s in (3,7):
            if len(g)<2*s+1: continue
            t=list(g)[-2*s-1:]
            A,B=sorted(t[:2])
            if A==B or t[-1] not in (A,B): continue
            if not all(sorted(t[2*j:2*j+2])==[A,B] for j in range(s)): continue
            mask=sum((t[2*j]==B)<<j for j in range(s))
            yield s,(A,B,t[-1]),mask,p-sum(t)
```

To verify an individual witness, trial-divide every integer through the end of its 102-wide interval, not just the eight designated candidates. The recorded rows are:

| mask | first prime | last prime | apex |
|---:|---:|---:|---:|
| 0 | 172027967 | 172028069 | 0 |
| 1 | 151160879 | 151160981 | 6 |
| 2 | 35625979 | 35626081 | 6 |
| 3 | 62306969 | 62307071 | 0 |
| 4 | 796953329 | 796953431 | 6 |
| 5 | 161636491 | 161636593 | 0 |
| 6 | 447040409 | 447040511 | 0 |
| 7 | 1377921899 | 1377922001 | 6 |

For the one-billion census the missing mask is decisive: a signed bank on the three-bit cube vanishing on all two-bit marginals can only be proportional to full parity (the seven lower Walsh coefficients vanish). It cannot have one zero entry unless the entire weight is zero. Conversely, supplying all eight masks immediately gives an exact two-site-marginal trade. The displayed square already ties two of the three cross-switch pair marginals and loses only the one across its two varying switches.

## Scope and historical connections

- [Phase danger clutters](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/01-canon/theorems/THM-2174-endpoint-phase-scale-obstruction.md) separate a shared finite phase from an exact global observable. The missing eighth word is a named obstruction, not a wheel average.
- [Omission basins and internal holes](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/gilbreath-omission-basin-internal-gap-holes.md) distinguish endpoint feasibility from a full interior certificate. Likewise the test here marks and excludes all unlisted prime candidates.
- [Eight-site rainbow gap/span frontier](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/weil-gilbreath-induced-eight-cycle-gap-span-pareto-front.md) has joint geometric and residue constraints. The switch bank carries them separately: same span, same pair boundaries, then physical prime realizability, then signed parity.

The [conditional undilated guard construction](https://github.com/eliottcassidy2000/math/blob/f83cf1b3a9060bb4fef23476e10f449ba81567ce/research/shannon-gilbreath-unscaled-simultaneous-dickson-shared-guards.md) is consistent with the census; neither this finite data nor the guards prove simultaneous prime realization at seven switches. The prime-2 boundary and the original conjecture are not addressed by these bulk witnesses.
