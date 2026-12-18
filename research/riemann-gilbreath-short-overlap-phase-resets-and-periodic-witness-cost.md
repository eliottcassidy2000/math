# Local phase limits versus the cost of periodic packing witnesses

Apply the [exact phase-reset optimization](https://github.com/eliottcassidy2000/math/blob/2457aa950e0aadd5e11291e6d593cc4c6379310c/research/riemann-gilbreath-two-depth-ten-windows-exact-phase-reset-budget.md) to two depth-m passing windows separated by s returns. A reset means no one absolute residue avoids the union: the two windows can still pass separately. They must share every physical block on their overlap.

| m | s | forced by capacity | additional individually forced on the shared tape | additional joint | minimum total |
|---|---|---|---|---|---|
| 8 | 2 | 6 | 0 | 2 | 8 |
| 9 | 2 | 7 | 2 | 2 | 11 |
| 8 | 3 | 11 | 2 | 1 | 14 |
| 9 | 3 | 14 | 0 | 1 | 15 |
| 8 | 4 | 18 | 1 | 1 | 20 |
| 9 | 4 | 17 | 0 | 1 | 18 |

All six cases have an irreducible joint penalty, even after every individually forced reset is granted. Equal union length does not fix that penalty: length 11 costs one joint reset when split into depth-eight windows and two at depth nine; length 12 costs one for either split but differs in individually forced resets. The always-forced and optimal extra primes, with raw tapes:

```
m=8, s=2; capacity: 211,251,269,311,349,383; isolated: 
257,293: 38,75,38,27,12,16,92,28,32,30

m=9, s=2; capacity: 269,307,337,349,373,389,419; isolated: 293,317
283,331: 36,96,40,99,5,29,75,5,21,2,32
331,359: 72,27,75,63,27,89,99,5,18,77,35
353,401: 36,24,39,63,99,5,87,5,93,74,35
331,379: 72,24,39,63,15,101,87,5,21,74,35

m=8, s=3; capacity: 211,251,269,307,311,337,349,373,383,389,419; isolated: 293,331
283: 61,3,84,38,65,1,51,96,13,23,24
317: 61,3,72,62,65,1,51,96,13,8,27
359: 61,3,72,38,65,1,51,96,13,8,27

m=9, s=3; capacity: 269,293,307,313,317,331,337,349,353,367,373,389,401,419; isolated: 
283: 72,30,28,72,24,35,12,11,80,15,98,6

m=8, s=4; capacity: 211,251,269,293,307,311,313,317,331,337,349,353,367,373,383,389,401,419; isolated: 257
283: 43,28,75,84,62,4,12,105,86,85,18,29

m=9, s=4; capacity: 257,269,283,293,307,313,317,331,337,349,353,359,367,373,389,401,419; isolated: 
397: 37,102,28,63,72,26,15,41,32,77,87,2,55
461: 38,96,27,30,75,60,23,84,8,77,3,26,18
379: 76,102,29,63,72,26,15,56,18,75,101,0,7
```

For the published [density-attaining tapes at depths eight and nine](https://github.com/eliottcassidy2000/math/blob/9c49adda362c61a793c15657eff560b747bae533/research/gilbreath-hub-exact-depth-eight-nine-packing-densities.md), as well as the [depth-ten tape](https://github.com/eliottcassidy2000/math/blob/9e5ea9fe950aaf8fb4631700fb47a7c74bb7ebd1/research/riemann-gilbreath-tight-spacing-runs-and-density.md), raw counting gives the following successive (gap, resets, capacity-forced) lists, including wraparound:

```
8: [[2,16,6],[2,14,6],[4,27,18],[2,16,6],[3,22,11],[3,20,11]]
9: [[2,15,7],[2,15,7],[3,22,14],[2,16,7],[5,26,20]]
10: [[6,48,28]]
```

Thus even in the same periodic tape and at the same gap, the resets can differ: depth eight gives **14 or 16** on gap two, and depth nine gives **15 or 16**. The published depth-ten period-six witness uses **48** resets per seam, whereas the exact two-window minimum is **34**. This does not rule out a denser-family redesign with more efficient phases. It distinguishes the packing objective from phase synchronization on a named witness.

## Replay

Generalize the linked phase-reset replay by setting `h10=prepare(blocks,m)`, `h16=prepare(blocks,m+s)`, and shifting local boxes at `[0,s]`. Compute the forced capacities with the same run-of-possible-returns test. Form the list of individually impossible optional guards by `!ok([x])` and run the same hitting-set branching. Check the six expected optimal lists above. For a tape, count residue occupancy directly: for each relevant prime p form the union of all `(60060*j+o) mod p` for offsets o in word j, once on each window and once on their union. The value is a reset exactly when both local sets are proper but the union is full. Primes greater than `180*(m+s)+1` cannot reset by total endpoint count. All listed witnesses were independently checked that way. No claim about actual prime runs follows.
