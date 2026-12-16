# The double-Gewirtz reshuffle rank is at least 65

**Conditional on two Gewirtz marks at one Moore edge.** This improves the [rank-63 bound](https://github.com/eliottcassidy2000/math/blob/c7aa0630c9572de7efd4d3b9c6abecc523446d7e/research/moore57-double-gewirtz-persistent-palette-rank-at-least-63.md) over every field. It does not apply to arbitrary holonomy.

Let m be the number of persistent paired colors. The [product-cycle obstruction](https://github.com/eliottcassidy2000/math/blob/ce48304198740cfda70288e60b19e69bec5e41a6/research/moore57-double-gewirtz-excludes-ranks-55-and-56.md) permits only low–middle, middle–low, middle–middle, middle–high, high–middle, and high–high, with the high–high pairs precisely the persistent involutions. Here low/middle/high are displacement 8/14/20. Inversion preserves the paired persistent set, so the high–high count h has the parity of m. If h is positive, the displacement budgets already imply m ≤ 40−3h (each high–high pair replaces four middle budget units but counts as one color). Thus whenever 37 ≤ m ≤ 40, even m has no high–high pairs, m=39 is impossible, and m=37 has exactly one high–high pair.

Read the oriented doubly marked overlap T by ordered marked row pairs. Put W=(T−4480)/6. It is an integer because there are 560 ordered marked row pairs, each giving displacement 8+6x with x one of 0,1,2. The [two-mark trace](https://github.com/eliottcassidy2000/math/blob/28a525faa6b9e0c308430ba0273c44d11f2353b7/research/moore57-double-gewirtz-edge-overlap-congruence.md) requires T≡400 mod 540, or W≡40 mod 90. A persistent color with displacements 8+6y on rows and 8+6x on columns contributes (8+6y)x to W. If the persistent colors spend b of the twenty column-side budget units, then 0 ≤ W−W_p ≤ 56(20−b); each of the 56 row stars can spend at most its remaining budget (even when only the marked row pairs are counted). Everything is symmetric in the choice of orientation.

* **m=40 or 38.** There are no high–high pairs, but we must also account for a possible high–middle pair. Let a and b be the full persistent budget units on rows and columns, respectively. Every persistent color costs at least one unit across both sides; a high–middle color costs three. If m=40 no such color fits. If m=38, at most one fits, but its inverse is a distinct persistent color of the same type, so none fits. Consequently a,b count middle colors and the number z of middle–middle colors is a+b−m. The persistent contribution is W_p=8b+6z. If either side spends 20, orient so b=20: W=160+6z with 0≤z≤2, impossible modulo 90. This already excludes 40. For 38 the only remaining case is a=b=19, z=0. It gives 152≤W≤208, again incompatible with W≡40 mod 90.
* **m=37.** One high–high involution costs four of the total forty units, and the other 36 colors each cost at least one. Therefore each is low–middle or middle–low, with 18 of each, and no residual budget. The persistent contribution alone gives W=18·8+2·20=184, impossible modulo 90.

Hence m≤36. The partition inequality gives m ≥ 55−2(r−55), where r is reshuffle rank over any field. Combining them gives **r≥65**. No feasibility is claimed at r=65.

This uses reversal, local budgets, and the global trace in that order. Averaging the displacements before identifying inverse colors would not distinguish the m=38 case.

## Equality at rank 65: the 2,900 overlap returns, for a different reason

The two orientations of W can be intersected before admitting a row-star profile. The following exact replay also tests m=35 and 36. Use tuple (h,z,s,t,u,v) for high–high, middle–middle, high–middle, middle–high, middle–low, and low–middle, in row/column order. Inversion forces all except h to be even. The row and column budgets are a and b. The same scalar W is read from either orientation, so it must lie in both intervals. The unique surviving tuple for m≥35 has m=36, eighteen persistent low–middle colors and eighteen middle–low, and W=220. Thus **if rank 65 is attained**, there are exactly 36 persistent colors and the **undirected overlap is 2,900**. In either orientation the residual budget spends 76 of its 112 weighted units across marked row pairs.

```python
out = []
for m in range(35, 41):
    for h in range(m % 2, m+1, 2):
        for z in range(0, m-h+1, 2):
            for s in range(0, m-h-z+1, 2):
                for t in range(0, m-h-z-s+1, 2):
                    for u in range(0, m-h-z-s-t+1, 2):
                        v = m-h-z-s-t-u
                        a, b = 2*h+z+2*s+t+u, 2*h+z+s+2*t+v
                        if max(a,b) > 20: continue
                        wr = 40*h+14*z+20*s+28*t+8*v
                        wc = 40*h+14*z+28*s+20*t+8*u
                        lo, hi = max(wr,wc), min(wr+56*(20-b),wc+56*(20-a))
                        for W in range(40, hi+1, 90):
                            if W >= lo: out.append((m,h,z,s,t,u,v,W))
assert out == [(36,0,0,0,0,18,18,220)]
```
