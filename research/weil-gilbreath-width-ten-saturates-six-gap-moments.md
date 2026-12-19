# Width ten supports up to six matched gap moments on all-prime rows

The [third-moment width-ten examples](https://github.com/eliottcassidy2000/math/blob/0fcf5dbceada843e55d00fee972a0ddf982fe734/research/weil-gilbreath-third-moment-width-ten-prime-2-alias.md) and [all-order parity barrier](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) leave a plateau: widths 7–9 are impossible, but width ten could in principle hide more than three moments. It realizes orders 4, 5, **and 6**, with explicit prime rows below. Six is the maximum possible order at width ten, even on arbitrary real rows when their first two entries and endpoint are pinned: seven interior unknowns and seven independent moment equations at order seven leave no change. Conversely each witness below is sharp in width, since matching three moments already forces width ten.

Every pair matches span, all gap moments through its indicated order, all signs including ties, and all parities at all layers. These are all-prime rows but **not** consecutive-prime rows.

## Order 4

```
2 3 5 7 13 53 83 233 1033 1429 → 1
2 3 5 7 11 61 71 241 1031 1429 → 3
```

Top change: `(0,0,0,0,-2,8,-12,8,-2,0)`. The common gap moments (power weights j^k with j=0 at the first gap) are `(1427,10002,71398,516042,3766726)`. Right-edge certificates:
```
1429 396 404 246 284 136 198 56 138 1
1429 398 392 228 232 108 118 32 46 3
```

## Order 5

```
2 3 5 11 47 251 331 1051 1609 1621 → 3
2 3 5 13 37 271 311 1061 1607 1621 → 1
```

Top change: `(0,0,0,2,-10,20,-20,10,-2,0)`. The common gap moments (power weights j^k with j=0 at the first gap) are `(1619,9660,59644,377136,2427268,15838080)`. Right-edge certificates:
```
1621 12 546 384 94 56 378 322 18 3
1621 14 532 328 178 168 322 154 6 1
```

## Order 6

```
2 3 5 29 233 353 881 953 1427 1931 → 1
2 3 7 17 263 313 911 941 1429 1931 → 3
```

Top change: `(0,0,2,-12,30,-40,30,-12,2,0)`. The common gap moments (power weights j^k with j=0 at the first gap) are `(1929,11564,75128,515564,3673400,26864684,200137208)`. Right-edge certificates:
```
1931 504 30 372 318 312 42 180 76 1
1931 502 14 444 334 244 2 220 100 3
```

## Verification and search

The integer top-change vector in each case is a translate of ±2 times the coefficients of (X−1)^m. The gap change is a difference of this stencil, killing every power moment of degree ≤m. For the width upper bound, use summation by parts on the gap moments as in the all-order barrier: at order seven the seven interior sites have seven independent power moments, and their Vandermonde matrix is nonsingular.

A replay formed every signed difference from each row, asserted equal signs and equal parity, took absolute values, and repeated through the apex. It computed each displayed moment using integer arithmetic and trial-divided every prime through its square root. To generate the final candidates, build matching right edges through the penultimate prime, then work backwards under each map h→|h−a| from terminal height 1 or 3. Each candidate terminal y must be the same prime on both sides, satisfy both ordered lists, and preserve the full right-edge sign sheet.

The [fixed-moment distinction in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md), [observer-boundary index](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md), and [span-as-pinned-register criterion](https://github.com/eliottcassidy2000/math/blob/77973fc289d3972aea1882971f1c7ba37bf62080/research/gauss-gilbreath-known-span-exact-pin-budget.md) explain why the diagnostic here is what remains after keeping common coordinates. None of these finite certificates supplies consecutive primality or a proof of Gilbreath.
