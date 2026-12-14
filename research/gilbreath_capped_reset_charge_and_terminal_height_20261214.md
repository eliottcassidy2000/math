# Exact charge and terminal height for capped Gilbreath resets

Start from the [cap and shortest reset theorem](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a) and its [atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/181f29a54ab1df0224104da552a71dcbd6a7f364). The fold is h ↦ |h−e|, a common nonnegative integer driver e for every possible height. Assume d≥2 and initial interval {d mod 2,d mod 2+2,…,d}. A reset that forgets the starting height and a reset to a prescribed terminal height have different costs.

**Exact charge identity.** Stop at the first singleton. If the endpoints immediately before fold i are a_i,b_i, then the total driver charge is
```
sum e_i = d−1 + sum max(0, 2 e_i − a_i − b_i).
```
Indeed the next upper endpoint is max(b_i−e_i,e_i−a_i), so the displayed excess telescopes. The interval remains a step-two interval. The first singleton must come from precisely two consecutive same-parity heights, as the fold is at most two-to-one; its driver is their midpoint, and both map to 1. In particular the minimum charge is d−1 and an already given word attains this minimum exactly when its drivers before and at the reset never exceed the current midpoint. The capped shortest-word construction uses C only when below the midpoint and otherwise uses the midpoint. So one word simultaneously minimizes length and charge, for every cap C≥1.

**Exact terminal price.** Write R for the shortest unspecified reset length in the cited cap theorem. From the first singleton 1, the shortest and least-charge continuation is empty for z=1, the single driver 1 for z=0, the single driver z+1 for 2≤z<C, and the two drivers 1,C for z=C≥2. No z>C is reachable after the first reset because a fold never exceeds the maximum of its input and driver. For z≥2 the continuation charge is at least z+1: some driver is at least z, and if total charge were at most z, the sole nonzero driver would be z, mapping 1 to z−1. A one-driver continuation for z≥2 would need e=z+1, ruling it out at the cap. These continuations thus give simultaneous optimal length and charge, including length R+2 at z=C≥2. In particular a physical word ending at a singleton z≥2 pays at least d+z, not merely d−1.

**Hostile contrast.** With d=8 the word (4,2,1) first resets to 1 at charge 7. The word (5,3,1) also first resets to 1, but the leading driver crosses the midpoint and adds exactly 2 to the charge (this example allows cap 5). With cap 4, reaching the terminal height 4 needs five folds, despite the three-fold unmarked reset. This is an exact statement about normalized fold words, not a statement that prime difference tails supply them.

Finite check: independent state-space enumeration over d=2,…,22 and C=1,…,7, keeping the least cumulative cost for each interval at each exact depth up to 30, agreed with both optima for all 735 terminal instances.
