# First-image automaton and exact nonbinary cooling through width twelve

This follows the [non-dyadic fixed-word bound](https://github.com/eliottcassidy2000/math/blob/659bda0b83fe18566a2dd9ec7ab9a0a401c18ba3/research/weil-gilbreath-fixed-synchronizer-nondyadic-staircase-lower-bound.md) and the [binary feeder optimum](https://github.com/eliottcassidy2000/abstract-structures/blob/cbba4d8b0c94f4493d6a0c64adc424689222b569/abstract-concepts/gilbreath-fixed-synchronizer-binary-feeder-optimum.md). The wider census below permits arbitrary integer feeders. It is still a finite test, not a proof of the conjectured formula everywhere.

In the moving clock, let x be an old strip in [0,H]^n and y the next strip under the constant boundary one. Then y_0=1, y_j=|x_j−y_(j−1)|. The whole first image is recognized by a nearest-neighbor automaton: starting at b=1, any next symbol a is legal precisely if
```
0≤a≤max(b,H−b).
```
Necessity follows from the two endpoints of [0,H]. Sufficiency is simultaneous at every site, because one may independently choose x_j=b+a or b−a in range once the entire candidate output word is fixed. Thus one can enumerate output words exactly once without scanning (H+1)^n starts. Binary output words are all feasible and remain binary under the same boundary, so delete those 2^n words immediately. Propagating and deduplicating the remaining integer output states gives the exact cooling date: each remaining state has a true antecedent, and dropping the binary states cannot lose a later hot state.

For H=3 group the automaton states into endpoints (0,3) and middle states (1,2). The counts of legal suffixes from representatives of the two types update by the matrix [[2,2],[1,2]]. Thus the total first-image count I_n has I_0=1, I_1=3, and I_n=4I_(n−1)−2I_(n−2). Its growth factor is 2+√2, rather than 4. The exact count after dropping the binary subspace is I_n−2^n.

| Cap H | Width n | Hot states at step 1 | Hot states one step before cooling | Exact cooling time |
|--:|--:|--:|--:|--:|
 | 3 | 8 | 15504 | 1 | 16 | 
 | 3 | 9 | 53296 | 3 | 16 | 
 | 3 | 10 | 182688 | 7 | 16 | 
 | 3 | 11 | 625184 | 15 | 16 | 
 | 3 | 12 | 2137408 | 33 | 16 | 
 | 4 | 8 | 73140 | 1 | 24 | 
 | 4 | 9 | 298914 | 3 | 24 | 
 | 4 | 10 | 1220513 | 7 | 24 | 
 | 5 | 8 | 309992 | 1 | 32 | 
 | 5 | 9 | 1503360 | 3 | 32 | 
 | 6 | 8 | 940580 | 1 | 40 | 
 | 7 | 8 | 2705604 | 1 | 48 | 

All twelve tests agree with the binary-feeder benchmark; in particular at cap 3 width 12, the exact front still contains 33 distinct hot states at time 15, all gone at time 16. These are actual arbitrary integer states of the synthetic strip, not merely surviving quotient-envelope states. At the same width the parity-only upper envelope can wait longer. This does not settle whether an integer feeder beats the binary formula at a larger width/cap and cannot certify supply of consecutive prime pulses.

## Replay

Encode the word least-significant-first in base H+1. Generate the first image by DFS using the transition above, recording only words with at least one symbol greater than 1. At each later step decode a code, set b=1, and in increasing slot order replace b by |x_j−b| while writing b to the new code. Drop entirely binary outputs, and use a timestamp array of length (H+1)^n to deduplicate the remaining codes. Stop on the first empty hot-state set. The extreme binary feeder gives an independent lower bound agreeing with every stopping time in the table.
