# A strict mark can remove an entire upper shell of Gilbreath heights

[Riemann's extreme-shelter theorem](https://github.com/eliottcassidy2000/math/blob/04b82804bea5074ff200e65b5fd4112056335d35/research/riemann-gilbreath-arbitrary-cap-extreme-shelters.md) removes cap C from a cone with one strict top entry. The [one-marked boundary compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/ff1c53ea45409c49163e37156e5daeeca5c413c0/abstract-concepts/gilbreath-one-marked-boundary-exact-two-state-driver-compiler.md) supplies an exact digit at a boundary with a single strict entry. Together they remove a whole upper shell, not just C.

Let the initial tape be in [0,C]. For a dependency interval I containing at least one strict entry, define
```
d(I) = min_{i in I, 0<a_i<C} min(a_i,C−a_i).
```
Then the apex of I is at most C−d(I), at every depth. With no strict entry the entire cone is binary after dividing by C and has the ordinary Pascal value. In particular a tape with no 1 or C−1 never creates C−1, even if it creates many new 1s internally. A strict mark therefore removes **two** cap levels, not just the maximum, whenever the inspected seed slice is certified to avoid the two adjacent levels 1 and C−1. More generally avoiding a boundary shell of thickness d−1 allows removal of d levels.

## Proof

Use induction on depth. If both parents are below C, then each is either zero or is bounded by C−d(I), since the parents have smaller dependency intervals and hence no smaller strict distance. Their absolute difference is also at most C−d(I). A parent equal to C must have an entirely extreme dependency interval by the extreme-shelter theorem. The sibling parent shares all but one of its leaves with that interval; therefore the entire cone has exactly one strict leaf, at its outer boundary. Let its value be u. All drivers incident to that boundary are 0 or C (the rest of the seed is extreme), so the boundary folds only between u and C−u. This gives the required exact upper bound in the exceptional branch. It also rederives the extreme-shelter claim simultaneously if desired.

Sharpness at every positive depth r: take a length-r+1 seed (C,0,...,0,d). Its boundary u=d meets zero for the first r−1 folds and meets C at the final fold, since the driver windows meet the single C only then. Its apex is C−d. Thus the cap loss cannot be strengthened from the distance register alone.

## A compact moving-slice certificate

For the drivers along a marked right boundary, the source intervals grow left one position at a time. Until the first strict seed, read the extreme phase by Pascal parity. After it, use cap C−d(I_r) at depth r; later strict marks can modify the certificate only when they set a new distance record. One floor elevation certifies an entire collection of triangular cells without reading any comparison signs in those cells. This is an integer cap supply for the [cap-two moving collar](https://github.com/eliottcassidy2000/math/blob/3dff97cde0ca9a6c6e260d59512e6147128fb753/research/riemann-gilbreath-ternary-island-two-count-collar.md), not a claim that such marked slices recur on the actual prime tape. The distance record is a second marked staircase, distinct from the location of the first strict seed.

The graph analogy is precise at the level of the proof: overlapping intervals differ in one boundary label, just as the [sliding chord](gauss-gilbreath-shared-driver-windows-adaptive-erasure-transition.md) keeps a shared prime and changes the endpoint row. The [Pythagorean two-sheet relay](../05-knowledge/results/straight_crossed_neutral_pythagorean_braid_relays_20261208.md) supplies the reflection idea, and the [Zeckendorf seam](../05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) separates the exact local phase from the independently needed height budget.

## Do not substitute one deeply strict mark for the minimum

For C=77 the positive seed (17,9,1,77) folds through (8,8,76) and (0,68) to 68. Although the marked value 17 is at least 14 from the extremes, that does not establish cap 63. A cover by deep marks establishes only the existence of a strict mark in each window unless the other strict seeds are separately screened. The zero-tail seam in [Lagrange's note](https://github.com/eliottcassidy2000/math/blob/42dd04253dd5ead92a339b70d2aadd3e6108c7a5/research/lagrange-gilbreath-zero-tail-reads-and-deep-shell-marks.md) still follows independently: once a binary bulk reset has been proved, the exact head stitches onto it with no separate parity tail.

A way to certify the missing condition without reading every magnitude exactly is to work at the source level in two passes. Under the already verified cap C, screen every source site for membership in {0,C} ∪ [d,C−d] (any rigorous interval or residue restriction suffices); then cover the target windows with known strict marks. The screen and cover are logically separate. If the screen fails, keep the original one-level stage, or isolate and separately verify every cone meeting a screen exception.
