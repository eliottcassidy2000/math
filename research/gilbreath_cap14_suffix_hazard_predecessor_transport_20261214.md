# A suffix hazard does not determine its same-predecessor extension

[Euler’s exact suffix diagnostic](https://github.com/eliottcassidy2000/abstract-structures/blob/08c4e44496c11a8bd1d552f4171dfeeb0ab80a8d/cards/marked-ray-escape/gilbreath-cap14-suffix-hazard-noisy-taps.md) is on the cap-14 mode-2 relative-shape bank. The deepest seven-bit window at 58 labels determines the earlier hot-trial set within the suffix model. It does **not** determine that set after attaching even one common older half-gap, including a jointly wheel-admissible extension. This note distinguishes two ways of extending a suffix: append the same driver on the already formed right edge, versus prepend the same old gap to the original input. Neither establishes an unrestricted prime-wall claim.

## Transfer identity and exact stop

Take the incoming half-gap word H (the displayed half-gap word without its trial successor g). Write E for its complete right edge, shallow to deep, and L for its complete left edge in the same depth order. Prepending half-gap y≥1 leaves all the old cells of E in place and appends exactly one:
```
b(y) = fold_{l in L} abs(x-l), starting at x=y.
```
This follows by building the new leftmost cell at each depth: its right neighbor is the recorded left-edge cell at the preceding depth. In particular, attaching the same original y to two suffixes can append different right-edge b values. If y≥sum(L), no subtraction reverses sign, and b(y)=y−sum(L).

For the right-edge automaton retain two registers. The live one is (r,F(1),…,F(g)), computed through the complete edge including any binary tail. A committed copy stores the values as of the last entry >1 (or the initial register if none). A new edge entry b acts by r→max(b,r−b) and F(a)→abs(F(a)−b) in the live register; update the committed copy exactly when b>1. Hence reads at a stop agree with Euler’s diagnostic, and binary entries that vanish from that read can still change the next committed answer.

The edge of a capped incoming word has all entries ≤7, so before extension each live coordinate is between 0 and 7. For b≥7, the appended entry commits r'=b and F'(a)=b−F(a). A trial is then hot exactly when its live pre-extension value was zero. Consequently the output of each pair is stationary for y≥7+max(sum(L_A),sum(L_B)), regardless of how large the predecessor is.

The wheel-admissible tail of that finite check is exact. An old word of n labels stays admissible upon adding the predecessor unless its residue set has exactly one missing residue and the new label occupies that residue. For odd primes this excludes at most one y class per word, at most two for a pair. Prime 2 is automatic (offsets are all even). For primes above n+1 there cannot be a full residue set even after attachment. Every joint local allowed set is nonempty, so the Chinese remainder theorem gives arbitrarily large admissible y. Thus if a disagreement persists at the stationary endpoint, there is an admissible y above it. This is admissibility of shapes, not occurrence as actual consecutive primes.

## Exact extension counts

Counts are ordered as (successor flag, set of earlier hot-trial addresses); each counts the collided pairs separable by *some* common predecessor under its condition. Collision sets are on the original binary window, not on a newly computed block.

| Labels | Collision pairs | No extension | Arbitrary positive y | Jointly admissible y | Jointly admissible y≤7 |
|---:|---:|---:|---:|---:|---:|
|56|65|(39,5)|(60,22)|(55,22)|(23,16)|
|57|24|(12,1)|(20,4)|(18,4)|(4,2)|
|58|20|(6,0)|(19,1)|(16,1)|(7,0)|

At 58 labels, the trial-set witness has common seven-bit block 1101000. The respective half-gap words, including the trial successor, are:
```
237326732345676515121515454323765432345673215154515673267
376237651545432376543234567323454515121515676543237623732
```
With no extension both earlier sets are empty. Prepend the same half-gap y=12 (full gap 24). The two extended words are wheel-admissible, the new edge entries are 3 and 2, both successors are cold, and the earlier sets become {2} and empty.

For comparison, in the common-edge experiment allow any common continuation from {0,…,7} of arbitrary length. Exact reachability on the product of the two finite register machines proves that in the 58-label bank precisely 11 of 20 pairs can ever differ on the earlier set, first at length one for one pair and length two for ten. None of the 14 pairs that originally agree on the successor flag can be made to disagree on that flag by a common edge continuation. The left-gap experiment breaks that statement: ten of those fourteen can be made to disagree on the successor flag with a jointly admissible common predecessor. These are exact tests in different input frames, not interchangeable estimates.

If the common predecessor must itself preserve both the cap and the mode at the new join, there are exactly 4, 3, and 0 jointly admissible (collision pair, y) cases at 56, 57, and 58 labels respectively. Thus the 58-label failure is across an ambient context, not a counterexample confined to pairs of 59-label words obeying the same homogeneous strip assumptions. Conversely, among such 59-label words the original seven cells *together with the preceding half-gap* determine the relative shape: two distinct candidate suffixes in a coarsened fiber cannot both accept that half-gap.

[Replay, with prime-mask and reachability checks](https://github.com/eliottcassidy2000/math/blob/bc9370e9d8bbbce45c0bf1f1b41886e9712517ab/research/replay_gilbreath_cap14_suffix_transfer_across_predecessor_20261214.js). For use on full prime history, the next object to mark is the left-edge transfer function, not just the old gap or the old diagnostic.
