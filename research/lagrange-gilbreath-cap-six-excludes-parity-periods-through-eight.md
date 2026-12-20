# All parity periods through eight fail the long cap-six prime wheel

The [ternary separator](https://github.com/eliottcassidy2000/math/blob/e98b4d84a9154fb7a759a0abb72460ab39d40175/research/hadamard-gilbreath-ternary-cone-parity-first-witness.md) turns the last nonbinary value into a condition on a complete parity interval, and the [depth-51 cap-six theorem](https://github.com/eliottcassidy2000/math/blob/c4e795bf043a6b6b3028dd1444fb3fdc013219fc/research/cauchy-gilbreath-cap-six-ternary-cooling.md) removes heights above two. In particular we can rule out one family of possible surviving cones: **no 53 consecutive odd primes with gaps at most 12 have a half-gap parity word of period h for any 1≤h≤8**. This excludes short periods from every putative height-two cone at depth 51 or later. It does not exclude periods 16, 32, or 64 or prove binary cooling.

Period h means equality at every distance-h index where both bits are present. Test all circular words of length h up to rotation, with all starting phases allowed. For starts at most 19, a block of 53 odd primes must cross the gap 113→127, already too large for the cap. For larger starts use the following finite certificate.

## Wheel path proof

Cut the sorted cyclic residues coprime to the wheel at a gap larger than 12. No permitted path can cross such a cut. Retain only runs of at least 53 residues, although a permitted path may skip entries within a run. At a site x and phase k put D(x,k)=1 plus the maximum of D(x−d,k−1) over existing predecessors, using zero when none exists. The step set is {4,8,12} when the predecessor's bit is 0 and {2,6,10} when it is 1. All phases use the singleton seed, so all starts and all skips are covered. This is exact for the wheel relaxation; it needs no assertion that a wheel path consists of primes.

The surviving rotation representatives with path length at least 53 are:
```
h     wheel through 13      wheel through 17       wheel through 19
1     —                     —                      —
2     1                     —                      —
3     —                     —                      —
4     1,5                   1                      —
5     —                     —                      —
6     21                    —                      —
7     9,21,43,55             21,43                  —
8     17,19,21,25,45,85       17,19,21,25,45          —
```
Representative integers read the first bit at the least significant bit. The wheel-19 bound of 52 sites is sharp in that relaxation: start at 6311489 with half-gaps `456421266126456663664324234663246542432643242366432`. This ends at 6311891 with period-four parity. It covers every residue mod 23, so it cannot be translated to an all-prime run above 23. This distinguishes sharpness on the stated wheel from an actual run.

## Replay

```python
from math import prod

def runs(primes):
    M = prod(primes)
    ok = bytearray([1])*M
    for p in primes:
        ok[::p] = bytearray(M//p)
    s = next(i for i in range(M)
             if ok[i] and not any(ok[(i-k)%M] for k in range(1,13)))
    out, C = [], []
    for r in range(M):
        x = s+r
        if not ok[x%M]: continue
        if C and x-C[-1]>12:
            if len(C)>=53: out.append(C)
            C=[]
        C.append(x)
    if len(C)>=53: out.append(C)
    return out

def rotations(w,h):
    for j in range(h):
        yield (w>>j) | ((w & ((1<<j)-1)) << (h-j))

def survives(w,h,blocks):
    for C in blocks:
        D={}
        for x in C:
            row=[]
            for k in range(h):
                j=(k-1)%h
                steps=(2,6,10) if (w>>j)&1 else (4,8,12)
                z=1+max(D[x-d][j] if x-d in D else 0 for d in steps)
                if z>=53: return True
                row.append(z)
            D[x]=row
    return False

candidates={h:[w for w in range(1<<h) if w==min(rotations(w,h))]
            for h in range(1,9)}
for ps in ((2,3,5,7,11,13),(2,3,5,7,11,13,17),(2,3,5,7,11,13,17,19)):
    R=runs(ps)
    candidates={h:[w for w in C if survives(w,h,R)]
                for h,C in candidates.items()}
    print(candidates)
assert not any(candidates.values())
```
