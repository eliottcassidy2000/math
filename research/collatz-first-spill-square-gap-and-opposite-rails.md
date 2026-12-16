# The earliest fresh spill rival is far from the square clock

This checks the square parameter in the [exact 53-step first-spill compiler](https://github.com/eliottcassidy2000/math/blob/52199e977256a04b91c4c0680ffeddd28100a443/research/littlewood-collatz-first-spill-exact-fresh-rival-lengths.md). It concerns the unique optimal k=10 word and its square subfamily, not later rivals or a proof about universal descent.

Let m=37,885,225 mod P=8·3^14. Write R for the smaller rival seed on the optimal 53-step receipt, and take m=r². Replaying the inverse word gives
```
3^14 R = 2^52 m − 12,712,825.
```
Indeed, the initial spill has slope 9^10/2 in m, and the 53 inverses have slope 2^53/3^34. The intercept follows by applying the word to the spill at the first admissible m (both sides are affine). With D=3^7 and J=2^26 the relation becomes D²R=(Jr)²−12,712,825. The product seam is present exactly when 19 divides r. Neither square on the rising arm nor the seam forces a square on the optimal rival.

## Exact aperture around the rival

The positive root classes r mod P are
```
535453, 9030485, 10101391, 18596423,
19667329, 28162361, 29233267, 37728299.
```
There are four odd roots mod 8 and two roots mod 3^14, since the parameter is 1 mod 3 and its two unit square roots lift uniquely. CRT gives these eight residues. On them the residue e=Jr mod D is either 629 or 1558. Put q=(Jr−e)/D. Then
```
R−q²       = (2Jre−e²−12,712,825)/D²
(q+1)²−R  = (2Jr(D−e)+(D−e)²+12,712,825)/D².
```
They are both positive and *both increase strictly* with r within each root class. Thus q² and (q+1)² really are the nearest squares on each side. Evaluate just the least positive root in each class. The exact minimum distance from R to any square is **9,451,142,658**, attained at r=535453 by the upper square. If the mod-19 seam is required, repeat with the least root divisible by 19 in each of the eight classes. The exact minimum is then **515,988,848,130**, at r=29,233,267, again to the upper square. In particular neither the natural shift +1 on a long odd prefix nor the −5 shadow's shift +5 can put this optimal rival exactly on a square. The two-clock marks survive on the ascent but cannot all extend along the shortest real receipt.

The aligned companion arm at 2x+5 has shifted height exactly twice x+5. On row i, the primary x+5 is a square iff 10−i is even, and the companion is a square iff 10−i is odd. Thus **each row has one square arm but no row has two**, even with the shared mod-19 seam. This is not about the rival arm. It is the named-port distinction used in the [square-sum archive](square-sum-marked-21-7-and-24-8-port-edits.md) and [first-hit boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md).

## Reusable test beyond the spent ternary reserve

For any fixed first-spill rival word with total inverse length L and H odd inverses, its slope in m is 2^(L−1)·3^(2k−H). On square m, asking also for a prescribed shifted-square rival reduces to a difference of squares when L is odd and H is even. For other parity pairs, clearing squared denominators gives an inhomogeneous Pell-type equation with squarefree multiplier given by the remaining 2,3 parity bits. In either case the original reverse progression and strict size guard still have to be applied. A modular square on the table is a much weaker condition than a square root of the shifted rival.
