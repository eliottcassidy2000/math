# Third square join: later blocks excluded through 75 inverses

For the fixed sharp length-(32,32) pair, [all initial-ascents sites are excluded through length 69](https://github.com/eliottcassidy2000/math/blob/fac9dd3cedb92a8b33d7832809c85f8493f7000c/research/collatz-third-fresh-square-join-exclusion-69.md). There is a sharper statement away from the first eligible block: at a landing j=3q+r, q≥2, r=1 or 2, still inside the original repeated `110` ascent, a third fresh raw-square join from a smaller positive source is excluded through **75** inverse steps. Thus any improvement past 69 can concentrate on the two first-block landings j=4,5 until 75. No assertion for the first block beyond 69 is made here.

Run the exact-layer marked-prefix replay in the cited 69 proof at each L in 70…75, changing the loop start from q=1 to q=2 and retaining its original cutoff (9^q2^L<2\cdot8^q3^L). When detaching work into blocks, an explicit q≤300 cap is safe over these L and is not needed. The ledger is:
```
L   height/ternary   dyadic  full shared-exponent gate
70       86             0       0
71       90             0       0
72       94             0       0
73     1169             4       0
74     1269             4       0
75     7562            53       0
```
Every dyadic pass fails check or test3, before the expensive exactVeto stage. These are proof-by-exhaustion results over all allowed rungs k≥7, not a sample of starting seeds.

The independent fast replay treats an inverse vertex whose next ternary digit is known as a short grammar: at residue 0 the remainder must be all doubling; at residue 1 the next move is doubling; at residue 2 one can take the odd inverse or two consecutive doubles (unless the horizon ends after the first). Once the fixed ternary modulus is saturated, neither update needs to recompute the already-true prefix condition: the update on the checked residue is multiplication by two. The ordinary one-step enumeration with the same range and full prime bank reproduces the table, so this optimization is not needed for the theorem.
