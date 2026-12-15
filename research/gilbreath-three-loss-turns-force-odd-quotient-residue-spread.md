# The three-loss turning plateau cannot hide in a single odd-quotient residue class

Inputs: the [actual-prime localized Newton turning bound](https://github.com/eliottcassidy2000/math/blob/3406b024e99d5f1888c147a2b004d3e1a48d5871/research/gilbreath-moving-newton-rank-localizes-turns-to-zero-toll-odd-plateau.md), the [Bertrand plateau factor bound](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/gilbreath_odd_three_loss_bertrand_lucas_26_bit_certificate_20261214.md), and the [marked Pascal support viewpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/f92ae28c37bfa5f1596e6b4ffd35d204e0b1ce20/abstract-concepts/pascal-footprint-separation-by-binary-carries.md). The claim concerns the plateau whose turn count is at least 4,092 in the certified late-depth regime.

## An exact parity restriction on ancestry turns

Let a binary input be supported on one residue class modulo B=2^b. Trace any nonzero cell in row r backward along its **unique nonzero parent** at each step. The number of direction changes is at most
```
max(0, floor(r/B) + popcount(r mod B) - 1).
```
In particular with just one active input the bound is max(0,popcount(r)-1), independently of its position and the endpoint.

For a single impulse, split time first at the largest power of two at most r. At that time the only survivors are the two extreme endpoints; the remaining time is shorter than their separation, so the two later cones cannot meet. The final ancestry selects one of those two impulses. Its first power-of-two block runs straight to that extreme endpoint, and the argument repeats on the residual time. There is at most one turn per join between the popcount(r) straight pieces.

For a whole input residue class, after each B steps the support is still in that residue class because (1+S)^B=1+S^B. In a full B-step block, distinct impulses are separated by at least B, hence their cones are disjoint at every internal time. A surviving endpoint can receive only one contribution: the only possible overlap at the boundary comes from the two extreme endpoints of neighboring impulses, and those two cancel. The unique marked ancestry in every surviving full block is consequently straight. In the last partial block it follows one impulse, with at most popcount(r mod B) straight pieces. Concatenation proves the bound. Clipping to a finite input interval does not change any calculation in the chosen endpoint's dependency cone.

## Consequence for the actual three-loss plateau

Suppose an odd first failure has origin G=h+3 and the two early units are separate. Write H=G−1 (odd), and let r be the row of the unchanged H parent just before the second unit payment. In the raw dependency interval for that parent the archived plateau certificate gives half-gaps 1+H t_i, with t_i nonnegative integers. Absolute differencing from row one onward is H times differencing the t_i. Hence each internal zero-toll step of the marked plateau follows the unique nonzero parent in the parity tape t_i mod 2: its marked height after scaling is 1 and its sibling is 0. All these internal turns occur on that single parity ancestry to row r.

When the actual-prime rank receipt forces at least 4,092 internal turns, if the indices of *all odd t_i* in that cone lie in one class modulo 2^b, then
```
floor(r/2^b) + popcount(r mod 2^b) >= 4093.
```
Thus r >= 2^b max(0,4093−b). Also every prime factor q of G−1 satisfies r+1<=q−2 by the existing Bertrand argument, so this on its own gives q>=2^b max(0,4093−b)+3, in addition to other known cutoffs.

In particular, if only one normalized quotient t_i is odd, the required row index has at least 4,093 binary ones, forcing r>=2^4093−1 and every factor q of G−1 at least 2^4093+2. At lower depths in the rank-certified range, a putative three-loss failure must therefore have another odd quotient in that actual raw support. This is a restriction on the odd quotients, not on the number of large half-gaps alone: even quotients can be arbitrarily large without entering this parity calculation. No assumption that the prime tape is sparse in these quotients is made, and the remaining spread-out case is open.

A finite replay checked all lineages of residue-class tapes with widths 2–80 and powers B=2–128, totaling 22,120 width/row/modulus combinations for one deterministic sub-support per class. The proof is independent of that sample.
