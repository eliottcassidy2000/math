# Every minimum full-read omission-order bank, at every width

Take N+1 points, both endpoints retained, N≥4. We want all relative interior parity, allowing every coefficient report at each selected order. For each set bit D≥2 of N let r=N mod D. In a minimum bank choose *independently* one order from the following interval for each bit:

- **r=0:** choose 1 or 2.
- **r>0:** choose any order from r+1 through 2r.
- **Exception:** if N=2D−1, replace the largest bit's interval by r through 2r.

These intervals are disjoint and give precisely all optimal banks, so their lengths multiply to the exact count. For example N=54 gives [23,44] × [7,12] × [3,4] × [1,2], or 528 banks. N=55 gives [24,46] × [8,14] × [4,6] × {2}, or 483 banks. The [Mersenne](https://github.com/eliottcassidy2000/math/blob/facdf28499ea47080ad398e5d6c96f0378fa7cef/research/weil-gilbreath-mersenne-all-minimum-omission-order-banks.md) and [pre-Mersenne](https://github.com/eliottcassidy2000/math/blob/06e3b5f1701e62c9827e64dfa1378fcb181e4223/research/weil-gilbreath-pre-mersenne-all-minimum-order-banks.md) product laws are special cases.

## Necessary sectors

At a bit with r>0 test the cut at edge i=r. If it is not the center, use its XOR with its distinct reflected cut. This kills all reports, including the base, unless that edge is enabled (the base and its reflection differ by a sum of enabled exchange edges). Its order must satisfy m≤2r. If m≤r, any witness submask s≤r<D has low D-value at most r−m from S=N−m, contradicting s≥r−m+1. Precisely the displayed interval can pay for this test. At r=0 use the reflected pair at edge 1, which admits only m≤2.

The cuts coincide just when N=2D−1, i.e. for the top bit in the exceptional case. Test the single center: orders below r have no exchange edge, and their base crossing is zero from the [middle-bit formula](https://github.com/eliottcassidy2000/math/blob/8fb1c9cdbc3107f80f27b1ce668c96e388d8f08a/research/littlewood-gilbreath-full-order-bank-middle-seam.md), since r=D−1 has every low bit set and 0<r−m≤r. So one order in each interval is necessary. The ordinary reflected-pair argument includes odd N away from this center.

## Why the choices have no overlap penalty

For an ordinary sector put R=D+r and δ=m−r. The low D-submask of S is M=D−δ, with 1≤δ≤r (or δ=m≤2 in the r=0 sector). Consider just the submasks s of M. Away from the odd center, each gives the interval of left-half edges
```
[max(s,ceil((s+m)/2)), s+m−1].
```
Consecutive submasks have gaps q−(M mod q) at a carry of bit q, and this is ≤δ: if q≤δ it is immediate, and for q>δ it is equality since M≡−δ mod q. Thus every gap is ≤m. The displayed intervals have no gap between them (both terms of the next lower endpoint are at most the preceding upper endpoint plus one). Their union, before clipping to the left half, is [ceil(m/2),R−1].

For successive nonempty bit sectors the preceding right endpoint is r−1 and the next left endpoint is at most r, so the left half is filled. The lowest sector begins at 1. Reflection fills the right half. For odd N outside the exceptional case, only the center b=(N−1)/2 needs a separate check: if the top order m≤b, the preceding interval argument at b necessarily provides s≥b−m+1≥1, so the central selector's extra lower bound 1 is met. If m>b its base crosses by the middle-bit formula. In the exceptional case all noncentral edges are already covered by the lower sectors (their last R is r=b), and every order in the last interval has a crossing base. Hence the choices are independent and sufficient, at exactly the [minimum number of orders](https://github.com/eliottcassidy2000/math/blob/6766a516dd869379c1d83db26965b6f3329abe6c/research/littlewood-gilbreath-omission-order-popcount-all-widths.md).

This recovers the relative binary tape only. A complete bank can still miss an integer even excess.
