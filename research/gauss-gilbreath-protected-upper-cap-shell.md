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
