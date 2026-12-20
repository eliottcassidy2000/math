# The three sign locks double the translated Brier family

Use the [19-guard sign-lift classifier](https://github.com/eliottcassidy2000/math/blob/a8c74bd5332b27e514cc323891eba5d7d6533987/research/weil-brier240-sign-lock-and-sharp-noisy-parity-reads.md) with the [mod-127 exclusion and translation count](https://github.com/eliottcassidy2000/math/blob/ed388b31a63121270c4550d9753fdce807018b8d/research/nemenyi-brier240-obstinate-primes-translated-nineteen-guard.md). The 192 valid signed lifts are exactly 48 distinct patterns, each repeated four times. Flipping the triple {257,97,673} permutes the original 24 templates: it toggles the phase of 257, and adds 24 to each order-48 phase. Flipping the long pair likewise exchanges the two old assignments to the remaining lifted holes. Thus it suffices to take the original templates and their global sign negatives, since flipping all three groups is global negation.

**The negative half is disjoint even after all common exponent translations.** All original templates agree on the coefficient at 7. The possible translated coefficients there form a coset of ⟨2⟩ of order 3 in F_7*. The negatives lie in the other coset. None of these translations changes the guard support. Using the same mod-127 safe residues, there are therefore **5,760** ordinary translated CRT classes and **117,120** guarded classes, each containing infinitely many prime Brier coefficients by the same reduced-progression argument. No new Brier guard is needed. For comparison, calculating the least positive odd representatives by the published CRT replay with both x%W and (W−x%W)%W as the starting residues gives
```
least unguarded: 2112160014696968603494993770632257322853164749194779
least guarded: 43882979324947981399181733936434080529569368217834547
guarded modulus: 10340376412996037614071237949045187799504008468213815875390
auxiliary residue: 36
```
These are minima only in the indicated construction. The signs of the main CRT coefficient reverse; the auxiliary residue must still be chosen from the same verified safe set, not silently negated along with the coefficient.

## Erasure profile

For an exponent e and either lane, count the guards hitting that signed cell. A guard's erasure loss is the number of signed cells at which it is the sole guard. An exponent is jointly protected when both lanes have at least two hits. Direct replay over all 192 lifts gives worst erasure loss 108 (guard 3) every time. The entire individual loss vector is unchanged across the eight sign lifts of each template, although the jointly protected set need not be unchanged. There are exactly the [same six masks](https://github.com/eliottcassidy2000/math/blob/e0a10ce1130c9465932f418ef9196890e2e20a0a/research/euler-brier240-joint-erasure-six-masks.md) and the same sizes 24 or 26. This does not improve the separate larger-bank optimization.

For replay, use `out` from the linked sign classifier. For each row [p,d,r,s] in each of its templates and bit v_i in each solution, put a hit at e in lane v_i if e%d=r and in lane 1−v_i if e%d=s. Increment the owning guard at singleton lanes; record e if both lane counts exceed one. Compare every vector to the zero lift and deduplicate the recorded phase sets. Among the 192 assignments, 128 have (108 lost, 26 protected), and 64 have (108 lost, 24 protected). The six masks are a strictly coarser record than the sign certificate. Global lane reversal is invisible in both loss and protection.
