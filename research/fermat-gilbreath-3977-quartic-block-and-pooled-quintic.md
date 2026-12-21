# At the 3,977 Gilbreath cliff, quartic block reads fail but one pooled quintic works

**Scope.** This is an exact statement about positive synthetic continuations of length 4,080 and cap 8,192 after the actual prime anchor 159,999,997. It upgrades [Littlewood's matched-residue construction](https://github.com/eliottcassidy2000/math/blob/2fba1697604b9470ff41711f350908827faf1c77/research/littlewood-gilbreath-3977-isolated-apex-moment-obstruction.md) from two to four weighted moments beyond the block sum, with a sharp cap for the named actual residue data. It also extends [the pooled cubic comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/75f31a42f6ebdc0640f8b1d0f4317db2caad674f/abstract-concepts/tower-singer-single-read-and-gilbreath-third-moment-cap.md) to the next exact boundary. It is not a claim about adjacency of the synthesized prime sites.

Fix M=1155. Read every site residue mod M and every local power moment of degrees 0,1,2,3,4 on the aligned eight-gap blocks. Two tapes can agree on all these reads and differ only at normalized apex 3,977, and the smallest common maximum half-gap cap for the actual site's residue labels is **5,826**. Conversely, at cap 8,192, adding a single pooled degree-five moment over the 104 affected positions rules out this isolated flip. This last statement is separation of the specific isolated-flip pair, not a decoder for general apex differences.

## Integer lift of the lost Boolean mark

The Pascal map on the appended index interval is its own inverse over F2. At N=8,974,456 the raw index of gap 3,977 is N+3,976=137·2^16. Its supermasks within the appended interval are exactly the last 104 positions, i.e. thirteen complete eight-gap blocks. Thus every gap difference is an odd multiple of M on that tail and an even multiple of M elsewhere. Agreement of each eight-gap block's moments through degree four says that its difference polynomial P(X), after dividing the gap differences by M, is divisible in Z[X] by (1−X)^5. Indeed ordinary powers and falling factorials span each other's rational linear combinations, so differentiation at X=1 gives precisely the same vanishing conditions. All eight coefficients in a changed block are odd.

Under the cap 8,192, |P_j|≤7. The only such polynomials are the two signs of
```
(1−X)^5 (1+X)^2 = 1 −3X + X² +5X³ −5X⁴ −X⁵ +3X⁶ −X⁷.
```
For completeness the finite replay below enumerates all possibilities by dividing by (1−X)^5, not by testing candidate apices. In particular no fifth block moment can match. A higher coefficient bound of 9 permits order six, with (1−X)^6(1+X) and center coefficients ±9. The degree ceiling is order seven because all coefficients are odd and the polynomial is nonzero; (1−X)^7 attains it at coefficient bound 35.

For the quartic collision, put h_j equal to the least positive representative of the actual half-gap residue. For each changed position with coefficient a_j use the pair h_j+M max(0,−a_j), h_j+M max(0,a_j). Unchanged positions use h_j in both tapes. Both remain positive and share the actual cumulative site residues. Any pair with that prescribed difference and residue needs cap at least h_j+M|a_j| at that position. The actual half-gaps in this segment have maximum 75 and are themselves the least positive representatives. The thirteen block caps are:
```
5795, 5797, 5779, 5784, 5779, 5826, 5796, 5783, 5783, 5802, 5820, 5777, 5779
```
Any pair at a proposed cap lower than 5,826 is also within 8,192, where the polynomial is forced up to sign, so the lower bound applies to it as well. The [published integer cooling certificate](https://github.com/eliottcassidy2000/math/blob/3e495bb6131d3659732ead8a0e26d8d379ef5b18/research/littlewood-gilbreath-3976-4081-two-anchors-lucas-cliff.md) covers cap 8,192 through width 4,081. This imports its bounded conclusion rather than independently re-proving it: the normalized apex difference is an integer difference at precisely the designated width, and the original prime-2 wall is unchanged.

For the pooled quintic start the weight at any fixed origin in the affected interval. The shift from each block's local index changes the moment by lower local moments, all zero. For each of the two signs the degree-five difference is ±(5!)(4)M = ±480M. Thirteen such signed terms cannot sum to zero. Thus the same read that failed at a lower power once pooled now *separates* this specified collision at the next power, even if all block signs are free. Pooling over the 104 positions is intentional: parity-preserving changes on the earlier positions are not constrained by this calculation.

## Replay (Python 3)

```python
from itertools import product
from math import comb, isqrt

M, N, w, t = 1155, 8974456, 4080, 8978432
a = (1,-3,1,5,-5,-1,3,-1)
f = [(-1)**j*comb(5,j) for j in range(6)]
odd = tuple(range(-7,8,2))
accepted = []
for c in product(odd, repeat=3):
    q = [c[0], c[1]+5*c[0], c[2]+5*c[1]+15*c[0]]
    p = tuple(sum(f[i-j]*q[j] for j in range(3)
                  if 0 <= i-j < len(f)) for i in range(8))
    if all(x in odd for x in p):
        accepted.append(p)
assert set(accepted) == {a, tuple(-x for x in a)}
assert all(sum(x*i**d for i,x in enumerate(a)) == 0 for d in range(5))
assert sum(x*i**5 for i,x in enumerate(a)) == -480

tail = [i for i in range(N,N+w) if i&t == t]
assert tail == list(range(t,t+104))
assert [j-N+1 for j in range(N,N+w)
        if sum(i&j == i for i in tail)%2] == [3977]
anchor, stop = 159999997, 160076647
base = []
for x in range(2,isqrt(stop)+1):
    if all(x%p for p in base if p*p<=x):
        base.append(x)
gaps, last = [], anchor
for x in range(anchor+2,stop+1,2):
    if all(x%p for p in base if p*p<=x):
        gaps.append((x-last)//2)
        last=x
assert len(gaps)==w and last==stop and max(gaps)==75
x,y=gaps[:],gaps[:]
for i in range(3976,w,8):
    for j,c in enumerate(a):
        x[i+j]+=M*max(0,-c)
        y[i+j]+=M*max(0,c)
    assert all(sum((y[i+j]-x[i+j])*j**d for j in range(8))==0
               for d in range(5))
assert max(x+y)==5826
assert all((u-v)%M==0 for u,v in zip(x,y))
```

**Transfer dictionary.** The corrected automorphism-tower discussion distinguishes the entire action kernel from its fixed plane. Here the Pascal observer likewise gives an exact parity preimage but not a compatible bounded integer lift. Vanishing of named moments is the additional lift equation. The difference between 5,826 and the pooled quintic obstruction comes from integer coefficients in that lift, not from the number of reverse Pascal addresses.
