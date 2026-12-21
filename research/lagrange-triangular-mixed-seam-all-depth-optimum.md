# The triangular mixed-seam optimum holds at all large depths

[Littlewood's exact quotient search](https://github.com/eliottcassidy2000/math/blob/805bb0ad17aeb7ca1c9ab23d7132d123061b1dbf/research/littlewood-triangular-local-model-exact-mixed-seam.md) found the following for L=25,…,500. Here is an analytic proof for every L≥40 in its exact search window (and hence for all L≥40 above the fixed-presentation threshold where that window covers all finite marked models). The only ties are the reflected side offsets.

| L | Period m | Hexagonal minimum h | Side offset y |
|---|---:|---:|---:|
| even | L−5 | L−4 | h/2±1 |
| odd | L−3 | L−6 | (h±3)/2 |

The order is 6m(h²−hy+y²). Use the previous allowed window L−5≤m≤L+1, L−6≤h≤L+1 and 0≤y≤h, and its exact priced-word conditions. This is an all-depth result in the marked finite-model problem, not a finite-table halting reduction.

## Only the middle of each side can beat the candidate

It suffices to consider |m−h|≤y≤h−|m−h|. Indeed, outside that interval either y≤6 or h−y≤6, since |m−h|≤7. The norm is then at least (L−6)²−6(L−6)+36. Even with the minimum period, this costs more than the formal even candidate at L≥40: after dividing by 6(L−5), the positive difference is L²/4−12L+95. The odd candidate is cheaper still at these L: four times the order divided by six is (L−3)(3(L−6)²+9), which is less than (L−5)(3(L−4)²+4). Both comparisons just concern candidate prices; the candidates are verified below.

## Two closed-form tests

Up to signs, the associates of h+yζ in the excursion frame are (h,y), (y,y−h), (y−h,−h). A pure translation using four b-letters and d=0 has cost
```
 |z|+|2z−x|+|z−x|+4.
```
For the three associates these are h+|2y−h|+4, 4h−2y+4, 2h+2y+4. The first is least. Two b-letters at d=0 can only hit a side endpoint and then cost 2h+2, too expensive at these depths. The six-b-letter option from the exact search costs 2 ceil(h/2)+6. Thus the pure constraints are precisely
```
 2 ceil(h/2)+6 > L,   h+|2y−h|+4 > L.
```

For a mixed four-b excursion with d=m, take the associate (y,y−h). On the allowed middle interval its cost is exactly
```
 |m+y−h|+|m+y−2h|+|m−h|+4 = h+|m−h|+4.
```
Therefore every competitor must satisfy h+|m−h|+4>L. At the displayed candidate offsets this is also sufficient for the mixed check: both central associates give that cost; for the representative (h,y), the positive sign already costs at least m+y+4 and the negative sign at least m+h−y+4, strictly above L. For the other two representatives the negative sign costs at least m+h−y+4 or m+h+4. A mixed two-b word would require m to equal one of y,h−y,h; none equals m for either candidate. Zero b-letters are excluded there as well. Six b-letters or more cost at least m+6>L. The two candidates pass the pure tests and have mixed price L+1.

## Comparing the remaining integer corners

The norm is 3h²/4+(y−h/2)². Along any fixed period the smallest norm at a larger h is strictly above the candidate norm once h rises by one (the candidate added term is at most 9/4).

For even L the pure six-step test gives h≥L−5. At h=L−5, the mixed bound forces m≥L−3, and the pure four-step test forces |2y−h|≥3. Otherwise h≥L−4 and m≥L−5. These give just two candidate lower corners. In units of four times order divided by six, the first corner exceeds the claimed one by
```
 (L−3)(3(L−5)²+9) − (L−5)(3(L−4)²+4) = 2L+8.
```

For odd L, h=L−6 requires m≥L−3 and |2y−h|≥3. At h=L−5 the mixed bound still requires m≥L−3 and increasing h cannot improve the norm. At h≥L−4, the most favourable possible period is L−5, and the cheapest norm at h=L−4 adds at least 1/4 because h is odd. The difference from the claimed corner is at least
```
 (L−5)(3(L−4)²+1) − (L−3)(3(L−6)²+9) = 6L²−56L+106 > 0.
```
This closes the optimization and shows precisely why an integer side offset near, but not at, the most balanced point is forced. The [named kernel-versus-summary distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md) is used literally: the inherited pure module costs choose a narrow interval, but it is the common signed excursion that cuts out the corner.
