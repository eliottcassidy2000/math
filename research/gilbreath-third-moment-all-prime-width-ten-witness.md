# Sharp width-ten all-prime Gilbreath alias through the third gap moment

```
A = (2,3,29,71,97,149,173,263,349,577)
B = (2,3,29,71,97,151,167,269,347,577)
```

Both begin with 2,3 and end at 577. All entries were checked prime by trial division, but the rows skip primes. They agree on full comparison signs including ties, full parities, and gap moments through order three. The apices are 1,3. Width ten is minimal by the [all-order parity theorem](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) with m=3, since a difference of two changes the apex mod 4.

Zero-based full gap moments (orders 0,1,2,3) of both rows are (575,3482,23906,173066). The only top changes are (+2,−6,+6,−2) at indices 5 through 8. Taking a forward difference gives (+2,−8,+12,−8,+2) at gap indices 4 through 8, a fourth finite difference. This directly proves equality of the four moments. Even changes in the top row inductively preserve every parity.

## Exact certificates
```
2,3,29,71,97,149,173,263,349,577  |  2,3,29,71,97,151,167,269,347,577
1,26,42,26,52,24,90,86,228  |  1,26,42,26,54,16,102,78,230
25,16,16,26,28,66,4,142  |  25,16,16,28,38,86,24,152
9,0,10,2,38,62,138  |  9,0,12,10,48,62,128
9,10,8,36,24,76  |  9,12,2,38,14,66
1,2,28,12,52  |  3,10,36,24,52
1,26,16,40  |  7,26,12,28
25,10,24  |  19,14,16
15,14  |  5,2
1  |  3
```
For right-minus-left comparisons, the common sign rows are
```
+++++++++
++-+-+-+
-0+++-+
-+-+++
+-+-+
++-+
+-+
-+
-
```

## Search method

Use the terminal stencil above, the isolated basis shift with odd apex sensitivity at the first viable width, and retain pairs of prime prefixes that agree on all previously exposed comparison signs. To find a common terminal, work backward from target apex 1 or 3 on the first prefix: a fold a↦|a−b| inverts a nonnegative t to b+t and, if nonnegative, b−t. Deduplicate at each step. For each candidate prime terminal exceeding both penultimate primes, test the full second frontier and the opposite apex. The displayed witness is unconditional; no infinitude or consecutive-prime assertion is made.
