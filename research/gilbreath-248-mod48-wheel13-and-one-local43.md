# Mod 48 needs no uniform wheel check at 17 on this guard

The [five-anchor mod-48 proof](https://github.com/eliottcassidy2000/math/blob/f6d48bb71dd2156f14eed4d0260fca1278e5bb56/research/gilbreath_248_guard_mod48_two_rows_same_guard.md) used a wheel through 17. In the same named window and with the same anchors, retain only {5,7,11,13}. Modulo 3 the labels are already fixed by the mod-48 chart, and the prime 17 can be dropped completely.

The three lift counts change from 8,1260,12 to **12,4536,12**, giving **653,184** increasing lifts. The outside resets still take at most 25 and 37 folds, while the corresponding separations are 35 and 62. The same locality argument therefore allows checking just the 4,536 left lifts on the reference outer context. They give the same two depth-172 rows, both pass the 143 positive-depth guard cells and give exactly the same seven caps.

The [named mod-43 selector](https://github.com/eliottcassidy2000/math/blob/0a0957acc89a1947d9fa666b6c6c245aac910f0b/research/gilbreath_248_guard_mod48_two_rows_same_guard.md) also survives the weaker wheel. Excluding divisibility by 43 **at offset −31 only** leaves 1,512 left lifts (217,728 full lifts) and every one gives the reference depth-172 row. Thus there are two useful budgets: wheel through 13 for the guard verdict, or that same wheel and a single local 43 check for the whole row. Neither claims exact recovery of the raw prime labels.

## Reproduce

Run the replay in the original five-anchor note with W=[5,7,11,13] and expected values T=12,L=4536,R=12, hm=25,max=37, headDist=35,dist=62, all=2, positiveCells=143, bad and raises empty. To test exact-row recovery, before deriving support sets filter L by `l[151] % 43 !== 0` (151=182−31). The counts now are T=12,L=1512,R=12; the resets and distances are unchanged, all=1, and the sole pin list is 6,8,4. The seven caps in both tests are 56,24,6,6,8,6,6. The original replay checks complete outer resets before any cone can mix them with a changed left lift; individual caps or pointwise dominance are not used as a substitute for the joint check.

This is a finite weakening of the supplied raw observations. It does not classify what happens if any of 5,7,11,13 is dropped, or give a prime cap theorem outside this fixed guard.
