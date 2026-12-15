# A linear half-gap screen for the penultimate Gilbreath rail

This is an input-side test for the sign of a named fold, including the fold on the penultimate-ending rail. It complements [Ramanujan's sharp defect-budget test](https://github.com/eliottcassidy2000/math/blob/545c225cf28ddb9aeebc42dd0b3c284e213acf92/research/ramanujan_gilbreath_penultimate_first_charge_gate_20261215.md), which uses terminal heights and their pinned-model Pascal costs. Neither is a proof that all actual prime prefixes avoid the rail.

## Test

Write D(x)_i=|x_(i+1)−x_i|. Starting with the half-gaps of consecutive odd primes, compute the first folded row once. For a particular parent of a fold, let z be its contiguous leaf block in this first folded row, let n=length(z)−1, and put g=gcd(z), H=max(z). The parent is F=D^n(z)_0. If g=0 then F=0. Otherwise set
```
b = XOR over i ⊆ n of ((z_i/g) mod 2),
L = g b,  U = H − g ((H/g − b) mod 2).
```
Here i⊆n means a bit-submask. All folded values are multiples of g and the maximum cannot increase under successive absolute differences of nonnegative inputs. Modulo 2, the normalized fold is the Pascal rule. So F lies in [L,U] with step 2g. Compute separate bounds [L_A,U_A],[L_B,U_B] for the adjacent parents A,B. A **positive** left-minus-right move requires B>0 and A≥B. It is impossible if U_B=0 or U_A<L_B, and forced as a legal orientation if L_A≥U_B and L_B>0. This definition includes a tie with positive B as a legal move. If the test is inconclusive, it says nothing. It is not a single test using a common gcd: normalizing **each** overlapping block separately is legitimate and can tighten both parity bounds. The legality and a terminal charge budget are distinct checks.

At depth j from the half-gap row, use the two adjacent first-fold blocks of length j−1 and n=j−2. This takes O(j) gcd/max and parity operations for that gate, not a quadratic cone. Stop before touching the wall if the prescribed window excludes the even prime 2. If each block is supported on {0,g} with its own positive g, the screen gives both heights exactly; this includes cap-one fixed-height Rule 90 as a special case. The all-zero parent is treated independently.

## Real prime examples and finite scope

- At depth eight the consecutive primes 673,677,683,691,701,709,719,727,733,739 give half-gaps (2,3,4,5,4,5,4,3,3). The first-fold blocks give exact A=0, B=1 by parity alone after their range check. Thus that gate, placed as a penultimate-ending gate by extending the window one prime to the right, cannot take a positive left-minus-right move.
- A mod-4 chart **plus the strict first-fold signs** does not determine this legality even at depth two. The consecutive prime blocks (29,31,37,41) and (283,293,307,311) have half-gaps (1,3,2) and (5,7,2), respectively, with the same residues and strict rise/fall. At the next gate their parents are (2,1) and (2,5). Extending a block one prime to the right leaves these parents unchanged and puts the gate on the penultimate-ending rail. This is about a residue chart of the source and first signs, not identical full mod-4 triangles.
- [Replay](../04-computation/gilbreath_penultimate_gcd_pascal_prime_screen.js) scans primes through 300,000. At depth eight it excludes 16 of 25,987 gates (six by strict separation); at depth twelve it excludes two, one by strict separation. At depths sixteen and thirty-two it excludes none. The decline is important: this is a fast prefilter, not an asymptotic screening theorem. The replay uses the physical absolute-difference triangle as ground truth, not a simulated prime-gap distribution.

## Crosswalk and novelty

The [prime-residue/Pascal-pulse card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md) is the starting mechanism, but its mod-3 color and binary hypothesis cannot decide the general integer sign. Here a cap and a local gcd retain information in addition to the parity. [Staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) motivates checking the sibling intervals rather than assuming the rail's geometric address determines its value. The exact signed tournament error-correcting bank can repair XOR reads; it does not restore the range or the scale lost by taking parity.

Three archival draws and transfers:
- [March endpoint-parity computation](https://github.com/eliottcassidy2000/math/blob/9236511148700ffdce573cf834582300d8378735/04-computation/endpoint_parity_from_global.py): global cycle cancellation does not give the marked endpoint comparison. Use separate endpoint blocks, not one overall Pascal count.
- [June conditional-clearance wedge](https://github.com/eliottcassidy2000/math/blob/85654b894b7e935d23044afcf0c1a0a74fa40dd1/05-knowledge/hypotheses/HYP-2040-lrc-conditional-clearance-wedge-transitivity.md): an edge-local forbidden witness is separate from aggregate accounting. Here the cheap legality test is separate from the sharp terminal-cost exclusion; no LRC transitivity assumption is used.
- [July exact-fiber drift claim stub](https://github.com/eliottcassidy2000/math/blob/482740b9962ae2d818e83443c3ef4a1486690cb5/01-canon/theorems/THM-742-exact-fiber-second-order-drift-sharpening.md): the useful idea is replacing a single aggregate error with fiber-labeled ranges. Its asserted geodesic estimate does not transfer and is not used.
