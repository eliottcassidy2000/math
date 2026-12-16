# Next 192 representatives of every sharp twelve-mark progression

Independently reconstructed all **49,344** cap-233 CRT classes on the fixed leading cap-83 row using [Neményi's coverage search](https://github.com/eliottcassidy2000/math/blob/72641da12a2f26a186981d414de9387dccb7b1f5/research/gilbreath-shift-thirty-cap83-twelve-mark-233-exact-joint-census.md), pinning the [forced 233 class at half-offset 105](https://github.com/eliottcassidy2000/math/blob/26f78120e538ebfa46d24c9c4e3c3755a4d72f8f/research/gilbreath-shift-thirty-joint-233-forced-last-and-old-span-debt.md). Every interior of these progressions is composite by a wheel-prime divisor. Write (b+iM) for a representative, with (b) the least positive representative. The first new disjoint range is (64\le i<256), containing **9,474,048 distinct starts**.

The endpoint sieve through 2003 and then strong base-two endpoint tests give:

| Indices | Sieve survivors | First 1 pass | First 2 pass | First 3 pass | First 4 pass | First 5 pass |
|---|---:|---:|---:|---:|---:|---:|
| 0–63 | 64053 | 3914 | 214 | 18 | 1 | 0 |
| 64–127 | 63917 | 3956 | 263 | 20 | 2 | 0 |
| 128–191 | 64075 | 3889 | 250 | 12 | 1 | 0 |
| 192–255 | 63315 | 3896 | 245 | 13 | 1 | 0 |

The 0–63 check independently reproduces [Littlewood's result](https://github.com/eliottcassidy2000/math/blob/b90f680471b442c3ef7ad14886c2db04eae98ca4/research/littlewood-gilbreath-sharp-joint-progressions-census-and-prime-screen.md). In the new range, all **191,307** sieve survivors have a certified composite endpoint, in fact among the first five in increasing order. A passing strong test is not an assertion of primality; a failure certifies compositeness. No twelve-prime packet occurs in these ranges. There is no claim about representatives at or above index 256, other progressions or a uniform gap bound.

**Replay.** Generate `B,M,S,E2` as in the linked Littlewood proof, and reuse its `sprp2`. The following replaces the first-64 scan; the exact first row also checks the CRT class reconstruction.

```python
rows=[]
for lo in (0,64,128,192):
    hi=lo+64
    C=[0]*13
    for b in B:
        taboo=0
        for q,u,A in S:
            z=(-b*u)%q
            for r in A:
                i=lo+((r+z-lo)%q)
                if i<hi:
                    taboo |= 1<<(i-lo)
        for i in range(lo,hi):
            if (taboo>>(i-lo))&1: continue
            C[0]+=1
            n=b+i*M
            for j,e in enumerate(sorted(E2),1):
                if not sprp2(n+2*e): break
                C[j]+=1
    rows.append(C)
assert rows==[[64053,3914,214,18,1,0,0,0,0,0,0,0,0],[63917,3956,263,20,2,0,0,0,0,0,0,0,0],[64075,3889,250,12,1,0,0,0,0,0,0,0,0],[63315,3896,245,13,1,0,0,0,0,0,0,0,0]]
```

Here every secondary sieve prime exceeds 64, so in a 64-index block each residue contributes at most one taboo index. The data uses the [marked suffix/coverage distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/2cbf410cb96627f97bd3d79c4b01f3e4260f8d8a/abstract-concepts/marked-wheel-suffix-partitions-and-color-pair-clearance.md): the marked cover proves interiors composite first, and only a separate physical-start test can reject or certify the endpoints.
