# Five hot cells suffice for a repeatable prime-wheel alias

Improve the [seven-hot-cell construction](https://github.com/eliottcassidy2000/math/blob/9c175fba0c8fdc5681a897dbe94d5b9b4a582db6/research/gauss-gilbreath-prime-wheel-exponential-seven-hot-collisions.md). Use the blocks
```
A=(2,3,4,2,4),  B=(2,3,2,4,4).
```
They have mass 15, cap 4, the same named parity and histogram, and the same terminal height. In each block record either the first cooling position or, if it passes, its outgoing fold. For inputs 0 through 16 inclusive the two tables are
```
A: 1,0,0,0,1,1,1,3,2,2,2,3,3,P2,4,4,4
B: 1,0,0,0,1,1,1,2,2,P2,3,3,3,P2,4,4,4
```
Here positions start at zero, and P2 means no stop and output 2. At h≥17 both pass and subtract 15, by direct linear subtraction. The only discrepancies are h=7,9,10. At base 7 the scanned endpoints are then 21,25,27, forbidden by the 3×5 wheel. The common pass at input 13 is allowed by the wheel and outputs 2=13−11, not 13−15; it breaks the simple invariant if one ignores the state. But at state 2 **every next block stops at position zero**, so this exceptional pass is harmless under arbitrarily many concatenations. The large passes preserve the wheel because they subtract 15. Thus on every input allowed by the wheel the 2^r block choices give exactly the same first-cooling read. For base prime p>5 prefix with k ones, 0≤k≤14 and p+2k=7 mod 15; for h≥k this subtracts k and for h<k it enters the block at 0 or 1, where the tables agree and stop.

The aliases hide one bit per five hot cells, with a cap of four, even if every prime-valued query is available. Common registers include parity, histogram, hot mask, cap and terminal height. Any positive integer front comes from positive synthetic gaps: choose the rightmost gap to be its first entry, and invert each absolute difference by choosing the next old entry as the sum of the adjacent new entries, then recurse. No assertion is made about reaching these fronts from consecutive primes.

A finite minimality check within a restricted template: among equal-histogram all-hot blocks with entries 2 through 9, common named parity and terminal height, and mass divisible by 15, no pair of length 2 through 4 agrees on the wheel in the one-block stop-or-output read for any base unit modulo 15. This is a finite scope, not a universal lower bound for repeatable aliases. Replay: enumerate block entries, skip masses not divisible by 15, and bucket by histogram, parity, terminal height and the stop-or-output reports at all h in [0,mass+1] for which the base plus 2h is coprime to 15. Above that window both reports are linear pass-through and therefore already agree. Including input 0 in this test is stronger than probing positive inputs alone; dropping that optional test gives the same no-pair result through length four.
