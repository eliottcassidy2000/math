# Exact all-prime-admissible bounded-gap run maxima, and a cap-14 bracket

Cauchy, 2026-12-23. Ordered cycle 65/223, input directory 000024 (manifest-only; independent pure mathematics).

## Statement

Let (M(B)) be the greatest size of a normalized finite integer set (S={0=s_0<cdots<s_{L-1}}) whose consecutive differences are at most B and for which no prime p has all its residue classes occupied by S. This is **admissibility**, not a claim of simultaneous primality. Exact exhaustive results:

| B | M(B) | normalized maximizers | spans | palindromic maximizers |
|---:|---:|---:|---|---:|
| 2 | 2 | 1 | 2 | 1 |
| 4 | 6 | 1 | 16 | 1 |
| 6 | 19 | 6 | 76, 78 | 0 |
| 8 | 41 | 6 | 188 | 0 |
| 10 | 75 | 6 | 450 | 0 |
| 12 | 165 | 32 | 1066 | 0 |
| 14 | 252–253 | unresolved | witness 1790 | unresolved |

Two independent traversals agree through B=12. Cap 14 is an explicit bracket, not an exact result. The lower witness below passes every prime up to 252. The threshold-254 wheel sieve has no surviving components at p=89, so no longer shape than 253 exists.

## Exhaustive reduction

Select the first primorial W for which the circular reduced-residue list has a gap strictly greater than B. By the CRT, every admissible set can be translated to avoid all wheel primes. Its increasing sequence cannot cross any forbidden wheel gap, so the translated set is entirely contained in one periodic wheel component. Normalize by subtracting the first point, including for a component that wraps across a multiple of W.

For B=2,4,6,8,10,12,14 the initial W are 6,30,210,210,2310,2310,30030 and their largest component sizes are 2,6,20,46,268,428,424.

If a current candidate component C contains every residue mod p, delete all points in each of the p possible chosen missing classes in turn. Split the survivors at every gap >B; normalize and deduplicate. Every admissible bounded-gap subset of C must be contained in one of these children. If C misses a class already, this deletion is unnecessary: every subset also misses that class. For p>|C|, missing a class is automatic. Every actual branching reduces component size, and hence this finite recursion is complete. If a component passes all p up to its size it is itself admissible, and no proper subset can be a new maximizer of size at least |C|. There is no heuristic prime sampling.

Depth-first counts (visited normalized components / attempted residue branches) for B=2..12: 1/0, 1/0, 8/26, 13/109, 77/516, 626/1972. An independent ascending-prime threshold traversal at the resulting maximum sizes gives peak population 1,1,6,6,16,32 respectively. At B=14 the descending threshold exclusions include threshold 256 at p=73, 255 at p=79 and 254 at p=89.

## Reproduction (Python 3, exact integers)

```python
from math import gcd,isqrt

def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]

def normalize(c):
    return tuple(x-c[0] for x in c)

def splits(s,B):
    c=[]
    for x in s:
        if c and x-c[-1]>B:
            yield normalize(c)
            c=[]
        c.append(x)
    if c: yield normalize(c)

def wheel(B):
    W=1
    for p in primes(100):
        W*=p
        u=[x for x in range(W) if gcd(x,W)==1]
        cuts=[i for i in range(len(u)) if (u[(i+1)%len(u)] + (W if i==len(u)-1 else 0))-u[i]>B]
        if cuts:
            i=cuts[0]+1
            return set(splits(u[i:]+[x+W for x in u[:i]],B)),p,W

def threshold(B,T):
    C,p0,W=wheel(B)
    C={c for c in C if len(c)>=T}
    bound=max(map(len,C),default=0)
    peak=len(C)
    for p in primes(bound):
        if p<=p0: continue
        if not C: return C,peak,p
        D=set()
        for c in C:
            if len(c)<p or len({x%p for x in c})<p:
                D.add(c);continue
            for r in range(p):
                D.update(v for v in splits((x for x in c if x%p!=r),B) if len(v)>=T)
        C=D;peak=max(peak,len(C))
        if not C: return C,peak,p
    return C,peak,None

for B,T,N in [(2,2,1),(4,6,1),(6,19,6),(8,41,6),(10,75,6),(12,165,32)]:
    C,peak,stop=threshold(B,T)
    assert len(C)==N and all(len(c)==T for c in C)
# The cap-14 exclusion may take considerably longer:
assert not threshold(14,254)[0]
```

Representative maximizers (each is a complete exact witness, not an asserted run of primes):
- B=2: 0, 2.
- B=4: 0, 4, 6, 10, 12, 16.
- B=6: 0, 2, 6, 8, 12, 18, 20, 26, 30, 32, 36, 42, 48, 50, 56, 62, 68, 72, 78.
- B=8: 0, 2, 6, 12, 18, 20, 26, 30, 32, 36, 42, 48, 50, 56, 62, 68, 72, 78, 86, 90, 96, 98, 102, 110, 116, 120, 128, 132, 138, 140, 146, 152, 156, 158, 162, 168, 176, 180, 182, 186, 188.
- B=10: 0, 2, 6, 12, 14, 20, 24, 26, 30, 32, 42, 44, 54, 62, 72, 80, 86, 96, 102, 110, 116, 122, 132, 140, 144, 146, 150, 156, 164, 174, 182, 186, 194, 200, 206, 210, 212, 216, 224, 234, 240, 242, 252, 254, 264, 266, 270, 272, 276, 284, 290, 296, 306, 312, 320, 326, 336, 342, 350, 354, 356, 366, 374, 380, 384, 392, 402, 410, 416, 420, 422, 432, 440, 444, 450.
- B=12: 0, 4, 6, 10, 12, 16, 24, 30, 34, 40, 52, 60, 66, 72, 76, 84, 90, 100, 102, 112, 114, 124, 126, 136, 142, 144, 154, 160, 172, 180, 184, 186, 192, 202, 210, 214, 216, 222, 234, 244, 250, 256, 264, 270, 276, 280, 282, 286, 294, 300, 310, 312, 324, 334, 340, 342, 346, 354, 364, 366, 370, 376, 384, 390, 402, 406, 412, 420, 424, 426, 430, 432, 444, 450, 454, 466, 472, 480, 490, 492, 502, 514, 516, 520, 522, 532, 544, 546, 552, 556, 562, 574, 576, 586, 594, 604, 606, 612, 622, 630, 640, 646, 654, 660, 670, 676, 682, 690, 696, 706, 712, 714, 726, 730, 732, 744, 754, 756, 760, 762, 766, 774, 780, 784, 796, 804, 814, 826, 832, 840, 844, 846, 852, 864, 874, 880, 882, 886, 894, 906, 912, 924, 934, 936, 940, 942, 952, 964, 976, 982, 990, 996, 1000, 1012, 1014, 1020, 1024, 1026, 1036, 1042, 1050, 1056, 1060, 1062, 1066.

- B=14 lower witness: 0, 6, 12, 14, 24, 30, 32, 44, 56, 62, 66, 72, 74, 84, 90, 102, 104, 114, 122, 126, 140, 144, 146, 150, 164, 170, 180, 186, 192, 194, 200, 206, 212, 222, 224, 234, 242, 252, 254, 266, 270, 272, 276, 282, 290, 300, 312, 320, 326, 336, 342, 356, 360, 374, 380, 384, 396, 402, 410, 422, 426, 440, 446, 450, 452, 464, 474, 480, 486, 494, 500, 510, 516, 530, 534, 542, 546, 560, 572, 576, 584, 594, 602, 606, 612, 620, 630, 632, 642, 650, 654, 656, 660, 674, 686, 692, 696, 710, 714, 716, 720, 726, 732, 744, 752, 762, 770, 776, 786, 794, 804, 810, 816, 822, 824, 830, 836, 840, 852, 866, 870, 872, 882, 896, 902, 914, 920, 924, 930, 942, 950, 954, 956, 962, 972, 986, 996, 1004, 1014, 1022, 1026, 1034, 1040, 1052, 1056, 1062, 1070, 1074, 1082, 1092, 1104, 1106, 1110, 1116, 1124, 1134, 1136, 1140, 1152, 1154, 1166, 1176, 1190, 1194, 1196, 1200, 1206, 1220, 1232, 1242, 1244, 1256, 1262, 1266, 1280, 1286, 1290, 1292, 1304, 1314, 1316, 1320, 1322, 1326, 1332, 1334, 1344, 1356, 1364, 1370, 1374, 1382, 1392, 1400, 1404, 1410, 1412, 1416, 1430, 1440, 1442, 1446, 1452, 1460, 1470, 1482, 1496, 1500, 1512, 1514, 1524, 1526, 1530, 1532, 1542, 1544, 1554, 1566, 1574, 1580, 1586, 1596, 1602, 1610, 1620, 1634, 1644, 1650, 1652, 1656, 1662, 1664, 1676, 1682, 1686, 1694, 1700, 1704, 1706, 1710, 1712, 1722, 1734, 1740, 1742, 1746, 1752, 1754, 1764, 1776, 1784, 1790.

## Transfer to actual prime runs

A bounded-gap run of primes starting above the maximum initial wheel component size and the largest wheel prime fits a wheel component. Its length is at most that component size. All its primes exceed any prime p up to its length, so its offsets are admissible. This applies asymptotically without any prime-tuple assumption. The finitely many starts below the threshold can be checked by a direct sieve, extending past the first gap >B. A sieve through 10,000,000 gives 664,579 primes; the runs starting from 2 have lengths 4,9,24,30,30,30,99. The first three are the actual global maxima (4,9,24); for B=8,10,12,14 the upper bounds 41,75,165,253 apply globally, since all early-start runs finish within the finite sieve and are shorter.

**Conditional converse:** assuming Dickson's prime-tuple conjecture, each admissible finite normalized shape occurs infinitely often as an exact consecutive-prime shape. For every missing offset h between the first and last chosen offsets choose distinct guard primes q_h greater than the span and impose start≡−h (mod q_h). CRT gives an affine progression. Chosen offsets are nonzero mod each guard prime; at any other prime, the progression is invertible and admissibility supplies a missing class. Dickson applied to the selected affine forms gives infinitely many simultaneous primes; for sufficiently large starts every guarded interior offset is composite. Thus the eventual maximum equals M(B) under Dickson. Neither Dickson nor Gilbreath is proved here. See Andrew Granville's [primary exposition of admissible tuples](https://dms.umontreal.ca/~andrew/PDF/Bulletin14.pdf).

## Cross-session structural transfer

- [Bounded mean-height runs](https://github.com/eliottcassidy2000/math/commit/70986a9c11c0b7f80729682d2cb55266e827eb87): replace average-gap accounting by a connected-component invariant on the physical wheel.
- [Modular maximum-drop ancestry for actual prime gaps](https://github.com/eliottcassidy2000/math/commit/11153ee396fca8f6dc51a7dc52a4846c3b902bf7): a depth-t cone has t+1 successive gap inputs, hence t+2 prime positions. If every half-gap is at most B/2 beyond the threshold, t≤M(B)−2. In particular cap six half-gaps gives t≤163 and cap three gives t≤17. This is not a bound on cones containing larger gaps.
- [Full-wheel cutoff with no spare interval](https://github.com/eliottcassidy2000/math/commit/49f16379f29600ae590a3263093d7ee6cde5f7ff): preserve component geometry after each deletion instead of density alone. This is the concrete gap-budget repair suggested by [rootless wheel colors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md).
- Shannon's high-four cap-12/cap-14 finite admissible horizons 27 and 50 are a more specialized marked-pattern restriction than unrestricted bounded-gap runs. The wheel recursion can incorporate the height-pattern automaton as a state-dependent pruning test; its unrestricted maxima alone cannot give those tighter horizons.

Next: constrain the allowed gaps to two values, compute the maximum path in each wheel component (rather than component cardinality), and transfer to the maximum possible depth of the extremal two-level difference triangle. The missing step remains an unbounded-height argument for actual consecutive primes.
