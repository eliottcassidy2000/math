# Prime-run upper bounds and erasure in a Gilbreath cone

The cap-16 calculation is computer-assisted. The one-exception transfer concerns the finite absolute-difference cone on half-gaps, not the Gilbreath boundary anchored at 2. Finite congruence admissibility and actual consecutive-prime realization are treated separately.

## Ordinary gap cap 16: at most 391 consecutive primes
- The ceiling is unconditional for actual primes and exact for admissible patterns: **554** normalized extremizers, 346 of diameter 2948 and 208 of diameter 2952. I checked each one's missing residue at every prime ≤391. There are 277 reflection pairs, none fixed.
- Under [Dickson](https://dms.umontreal.ca/~andrew/PDF/Bulletin14.pdf#page=4) plus CRT composite guards, 391 would occur; none is known. A sieve through 200,000,000 counted 11,078,937 primes; the longest actual cap-16 run there has 99 primes (2 through 523). The unconditional actual bracket is **99–391**. Consequently every depth-390 interior cone from the prime-gap row sees a gap above 16.
- Replay using [the cap-run recursion](https://github.com/eliottcassidy2000/math/blob/295936309c87ca15e80d1a4039af6e7c6bfff8dd/research/prime-run-caps-erdos-covering-and-gilbreath-cones.md) and [the strict-pruning census](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md), with H=16, initial wheel 17#, and starting minimum 391 from the witness below. Prune only lengths <391 and memoize by next prime index and normalized block. The 17# rough wheel has maximum 696; actual starts up through 696 give at most 99. Higher starts yield admissible tuples since the primes exceed the run length. An independent exclusion search starting at 19# leaves no branch of size ≥392 after prime 109. Keep the all-prime admissibility check for equality cases: a second full replay of the 17# census explored occupied-class splits as late as prime 127 and independently reproduced both diameter counts. The intermediate wheel ceilings at 79, 83, 89, 97 are 400, 397, 395, 394.
- Witness: these are the 390 half-gaps, each a single digit. Accumulate double the digits starting at 0. Check for a missing residue at primes ≤391; larger primes are automatic.
  `136542462123432616813236421354512765162151537533313831515721543512732642451542732732135727324545732187233183432157267242343351356153751264242361363533433231627635615765612165427512432456427264333542123783162672151621662756346635343326735612331681563466815163651216533315123375348723123138345664543233613273324533318163218163272181324278723672331816654383433561237512765133365157236151323721`
- At depth 389 the extremizers have 256 zeros and 298 ones. All become binary by depth 22; first-binary counts are 26, 2, 4, 196, 326 at depths 16, 17, 18, 19, 22. Cross-checked the apex at the 16 offset indices that are submasks of 390.

## Gap cap 14 with one exception: the longest shape erases the large gap
- An actual block of 506 consecutive primes with exactly one ordinary gap >14 must be 253 + 253 by the [cap-14 ceiling](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md). There can be no such 507-prime block. Both arms must be among the 66 enumerated templates; [small starts are excluded](https://github.com/eliottcassidy2000/math/blob/a98e294f84e83f60e772864cf0c2e92e0bb7e9fc/research/prime-run-cap-fourteen-starts-through-10e56.md). The [pair-spacing bound](https://github.com/eliottcassidy2000/math/blob/60bf0f869d3d44b50f8660eaa1aff3f168c5529c/research/prime-run-cap-fourteen-exact-pair-spacing.md) makes the central half-gap X much larger than 162: subtract at most 1800 from the start-to-start lower bound and halve.
- In all 4,356 ordered arm pairs, the entire half-gap triangle has a fixed affine branch for X≥162. The big gap still affects row 255 but disappears from **all** of row 256, whose maximum can still be 32. First binary row ranges from 264 to 340; four pairs reach 340. Depth-504 apices split **2,180 zeros / 2,176 ones**. Thus this conditional-on-the-shape implication about actual primes is unconditional; existence of the shape is not.
- Proof: represent each entry as (s,c) meaning sX+c, with s=0 or 1. Equal slopes produce (0,|u−v|), otherwise use (1,(a−b)(u−v)) and require X at least minus its new intercept. Maximum required threshold over the census is 162. Slopes follow XOR: at depth 255 Pascal coefficients are all odd; at 256 only offsets 0 and 256 survive, so neither can bring index 252 into the allowed row indices 0–248. More generally, if the row at the first power of two above both distances to the ends exists, that is the exact first full erasure row: the preceding Pascal row has all coefficients odd, so at least one of its windows still sees the spike.
- Apex parity uses gap indices 0,8,…,504. An arm bit is the XOR of its half-gap bits at indices 0,8,…,248 (32 templates yield 0, 34 yield 1). The apex equals the left arm bit XOR the bit of the reflected right arm. Here is the numerical replay once the cap-14 census has supplied `winners`:
```python
from collections import Counter
G = [[(v-u)//2 for u,v in zip(w,w[1:])] for w in winners]
Tmax, apex, binary, h256 = 0, Counter(), Counter(), Counter()
for L in G:
    for R in G:
        row = [(0,x) for x in L] + [(1,0)] + [(0,x) for x in R]
        T, first = 0, None
        for d in range(1,505):
            nxt = []
            for (a,u),(b,v) in zip(row,row[1:]):
                if a == b:
                    nxt.append((0,abs(u-v)))
                else:
                    c = (a-b)*(u-v)
                    nxt.append((1,c))
                    T = max(T,-c)
            row = nxt
            if d == 256:
                assert not any(s for s,c in row)
                h256[max(c for s,c in row)] += 1
            if first is None and all(s == 0 and c <= 1 for s,c in row):
                first = d
        Tmax = max(Tmax,T)
        apex[row[0][1]] += 1
        binary[first] += 1
assert Tmax == 162 and apex == {0:2180, 1:2176}
assert (min(binary),max(binary),binary[340],max(h256)) == (264,340,4,32)
```
- Conditional sharpness: N primes need at least ceiling(N/253)−1 gaps above 14, and Dickson makes the bound attainable. Choose consecutive fragments of the extremal offset sets, independently place each arm in a unit phase at each prime ≤N, and use CRT to fix each relative translation. Increase successive translations by primorial multiples to make the seams arbitrarily large. Above N admissibility is automatic. Assign each skipped offset a fresh prime above the diameter and use CRT to force it composite; apply Dickson to the wanted forms. This also realizes every ordered arm pair conditionally. Neither apex bit is excluded, and this is not a wall result anchored at prime 2.

## Independent replay checksum

The independent 17# equality traversal visited 278,382 distinct states (normalized block and next-prime index); it reproduced both diameter counts. The 19# exclusion traversal started from a rough-wheel maximum of 595 and visited 149,554 distinct states with no surviving 392-site leaf, with its last occupied-class split at 109. Sorting the 554 templates lexicographically by their offset vectors, then reading their half-gaps as bytes in order, gives FNV-1a-64 `c55a57f7c3a4d61d` (standard offset basis and prime). A separate 13# cap-14 replay and in-place integer slope calculation reproduced threshold 162, both apex counts, and the depth-340 maximum.

## What changes with two exceptions

[Two-seam calculation](https://github.com/eliottcassidy2000/math/blob/35a8d04ebd999467b4893cd8060f4fb6fb7b40e0/research/gilbreath-cap-fourteen-two-seam-ray-obstruction.md): a common increase of both gaps disappears first at depth 511, but the direction (17,11) reaches the apex with coefficient 2. The two-seam extension cannot use only the binary recursion.
