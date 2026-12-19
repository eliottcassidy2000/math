# Phase-specific renewal at the actual right edge through 999,983

This is a second-checkpoint test of [phase-specific cooling at 299,903](https://github.com/eliottcassidy2000/math/blob/433706d08e058834dd426305b20b6aa11fb5c70a/research/gilbreath-prime-299903-parity-conditioned-cooling-cutoffs.md) and its [affine-fiber extension](https://github.com/eliottcassidy2000/math/blob/f7c5741d9229cec4a668cbcd6ca58c1b9df9fede/research/erdos-gilbreath-phase-conditioned-renewal-affine-fibers.md). It uses the actual prime-derived right edge, not random pulses. Future half-gaps may be any integers in [0,64].

Take the right edge of half-gaps of consecutive odd primes through 999,983. Its binary suffix starts at depth 19. Keeping only the first 5,000 entries is exact for the relevant depth range, because updating depth d reads no deeper than d. For first-batch width k and fixed initial parity e, initialize U_j=floor((64−e_j)/2) and iterate:
```
 e_j' = e_j XOR e_(j−1)
 U_j' = max(0, U_j − (1−e_j)e_(j−1), U_(j−1) − (1−e_(j−1))e_j).
```
At the boundary e_0 is the known bit and U_0=0. The quotient envelope follows by taking the maximum of the two signed half-differences and dropping the nonnegative quotient on the subtracted side. Let c(e) be the first date at which every U_j is zero, and S_e(t)=sum of e_k(i) for 0≤i<t. All downstream heights remain capped, because absolute difference does not exceed the larger parent. Their boundary x_k is now binary.

Use [the same published pulse price](https://github.com/eliottcassidy2000/abstract-structures/blob/78dfac372e4fb8f4d463fa4c25b0394007ca9088/abstract-concepts/gilbreath-ordered-launch-673-appends-at-999983.md), P(g)=62·2^floor(log₂g)+(g−1)(g+2)/2, for the next g launches. The paired test is min_e(S_e(T)−S_e(c(e)))>P(g). The common-date test replaces all c(e) by max_e c(e). Both tested depths fit strictly in the available old suffix and the remaining triangle preserves binary apices. At a fixed date all parity masks are reachable: propagation is triangular with unit diagonal and all binary inputs are allowed. The improvement is not phase exclusion or a measurement of the actual future tape.

| First batch | Next batch | Common absolute depth | Paired absolute depth | Saved |
|--:|--:|--:|--:|--:|
 | 4 | 6 | 733 | 730 | 3 | 
 | 4 | 15 | 1445 | 1445 | 0 | 
 | 4 | 23 | 2783 | 2771 | 12 | 
 | 4 | 31 | 3222 | 3218 | 4 | 
 | 8 | 6 | 840 | 816 | 24 | 
 | 8 | 15 | 1553 | 1540 | 13 | 
 | 8 | 23 | 2889 | 2880 | 9 | 
 | 8 | 31 | 3323 | 3315 | 8 | 
 | 11 | 6 | 860 | 840 | 20 | 
 | 11 | 15 | 1581 | 1555 | 26 | 
 | 11 | 23 | 2945 | 2904 | 41 | 
 | 11 | 31 | 3402 | 3359 | 43 | 
 | 12 | 6 | 853 | 835 | 18 | 
 | 12 | 15 | 1570 | 1548 | 22 | 
 | 12 | 23 | 2929 | 2900 | 29 | 
 | 12 | 31 | 3392 | 3363 | 29 | 

The 11+31 test saves 43 depths across all 2,048 masks. Both dates have bottleneck mask 303 (little-endian), certified cold at relative depth 183 instead of the common 219. Conversely at 4+15 the worst mask uses the common date and there is no saving. These are the earliest dates of two sufficient tests, not the earliest true cooling times. This does not raise the 673-append record.

## Exact first-batch check

For k≤4, start with every integer vector in [0,64]^k. Apply the absolute-difference recurrence, deduplicate equal vectors, and discard entirely binary vectors, since they stay binary. Until no hot vector is left, count the distinct hot vectors. This gives the exact uniform cooling date:
 
| k | Input vectors | Last nonempty hot-state count | Exact absolute date |
|--:|--:|--:|--:|
 | 1 | 65 | 1 | 154 | 
 | 2 | 4225 | 1 | 155 | 
 | 3 | 274625 | 1 | 158 | 
 | 4 | 17850625 | 2 | 158 | 

In particular, four launches are exactly cold at 158, while 157 still has two distinct hot integer vectors. The four-launch envelope gives 181. That separate source of slack must not be confused with losing the parity/date pairing.

## Replay specification

Sieve to 999,983; build the right edge with each h=(p_next−p)/2 as the new height at depth zero, then replace each stored height by the carry and send abs(carry−old_height) to the next depth. Truncate at 5,000 entries. Simulate each packed mask through relative depth 3,800 and store S_e and the first zero-envelope date. For each mask and price, find the first T with S_e(T)≥S_e(start)+P(g)+1, taking start=c(e) or max c(e), then maximize over masks and add 19. For the exact oracle use base-65 state codes and deduplicate each iteration. The incoming difference word is actual; the cap-64 restriction is still an assumption about future half-gaps.
