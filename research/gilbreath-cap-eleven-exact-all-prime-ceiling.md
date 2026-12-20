# The exact all-prime cap-eleven wheel ceiling is (137,23,13)

The [reflected replay through 41](https://github.com/eliottcassidy2000/math/commit/ae2526e28ac435e243ebfc9118058ceadb4f2432) places the all-prime lane-zero maximum between 136 and 140. Adding **43** makes the exact wheel upper bound 137. The winning phase has a 137-transition word that misses a residue at **every** prime, so the all-prime ceiling is now exactly
\[
 (137,\ 23,\ 13).
\]
These are unconditional upper bounds for consecutive primes and exact maxima of admissible tuples. The long word is not a consecutive-prime witness.

## Global upper

Use the reflected segment search through the primes 19,23,29,31,37,41,43 on the wheel through 17. Reflection leaves 12 base segments out of 22 and reverses the half-gap word without changing any lane. Refine physical intervals at each new phase, split at uncrossable gaps, and skip branches dominated by the best complete phase. The all-prime-admissible 136 path verified in the previous note supplies the lane-zero seed. The degree of a candidate segment is also bounded by its available mark count minus four. The numbers of dynamic scans at base and each added prime are 12,618,3318,1903,715,128,181,193. The exact maximum is 137, in \([66097,67387]\) with the omitted tuple \((4,3,27,28,9,4,34)\).

Lanes one and two already have 23- and 13-transition witnesses through 29, and respectively only 27 and 17 sites, so neither can cover any prime beyond 29. The earlier small-start argument works through 41; at start 43 the first four half-gaps are \((2,3,3,1)\), with row values \((1,2)\) and no valid initial transition. Thus this wheel gives the stated unconditional all-height prime bound in all three lanes.

[Exact global replay](https://github.com/eliottcassidy2000/math/blob/9f31955ed6c4f6a2a9fc88d0703c0d81c17002d8/research/gilbreath-cap-eleven-wheel-43-final-replay.js).

## Admissibility beyond 43

An independent scalar predecessor replay in the winning interval and phase gives exactly **one** maximum-length word there. Backtracking gives start 66328 in half-coordinates and the following word:

```
10,11,7,3,2,1,11,4,5,4,11,1,5,9,10,9,2,9,10,11,4,11,10,9,5,1,8,7,8,1,5,1,11,4,11,7,3,2,3,7,11,4,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,1,5,4,11,4,5,4,11,1,5,4,11,7,3,2,1,11,1,2,6,10,11,1,8,1,11,7,8,7,11,1,11,4,5,4,11,1,5,4,11,7,11,4,5,1,11,10,9,2,9,10,6,2,1,11,1,2,3,7,11,4,5,1,11,10,11,7,3,2,1,11,1,5,9,10,9,2,9,10,9,5,9,10
```

Its 140 half-gaps give 141 marked sites, span 1826 in original coordinates, and 138 consecutive lane-zero row values with all 137 adjacent changes nonzero. Taking cumulative half-gap offsets from zero, the direct residue check finds one omitted residue at each odd prime through 141:

```
3:2 5:2 7:4 11:2 13:11 17:6 19:5 23:7 29:22 31:9 37:22 41:14 43:12 47:46 53:9 59:8 61:1 67:6 71:2 73:9 79:3 83:5 89:8 97:1 101:24 103:4 107:8 109:11 113:2 127:2 131:5 137:1 139:2
```

This is exhaustive: the actual offsets multiply by 2, which preserves the odd-prime omissions and enforces the parity omission; any prime \(>141\) is too large for the 141 sites to cover. In particular the through-43 upper certification and the full admissibility of its winner close the earlier bracket. This certifies sharpness in the admissible-tuple model, not a claim of consecutive primes. Dickson together with an ordinary finite composite fence would imply occurrence.

The search uses [the wheel maximum-path omission ledger](https://github.com/eliottcassidy2000/math/commit/407b23dc798c15efd5415d566933da07040765dc) as motivation for carrying physical phase witnesses. The proof keeps [one name through reflection](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md), [one physical origin for every prime reduction](https://github.com/eliottcassidy2000/math/commit/d4f802fce6fa84191e75a085772203577752685c), and [the exact endpoint register for backtracking](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42). This is a finite bounded-alphabet result rather than a proof of the leading Gilbreath column.
