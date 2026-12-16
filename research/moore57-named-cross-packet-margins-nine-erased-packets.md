# The named cross-packet decoder can erase nine packet coverage masks on one shore

Work in the hypothetical 90-site equality model. The [two named coverage banks](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md) determine the cross-packet graph even in the nonnegative real relaxation. The full data on one shore can in fact repair **any nine erased packet coverage masks on the other shore**, before applying that decoder. More generally the erasures need not be whole masks: up to nine missing values in each anchor row of the one bank can be reconstructed independently, even if the missing packet labels vary with the anchor.

## Use the same two margins in a third, known matrix equation

Write X for the cross-packet matrix, and N₊,N₋ for the two 45×90 labeled five-anchor incidence matrices. The left margin L=N₊X is indexed by positive anchor and negative packet. The right margin R=XN₋ᵀ is indexed by positive packet and negative anchor. Complementing the supplied grid masks gives these margins. They satisfy
```
L N₋ᵀ = N₊ R.
```
With R complete, the right-hand side is known. For each row of L subtract the terms that were supplied. The remainder is a linear combination of the named negative-packet incidence columns for the erased terms in that row. Any nine of those vectors are linearly independent over R, so solve this small exact system row by row. The sign-reversed statement uses L complete instead.

## Why the dependence requires ten columns, and its first shape

A nonzero real dependence of these incidence columns has coefficients of both signs: every column is nonnegative and has weight five. Pick a positive coefficient's five-set. Every one of its anchors must occur among the negative coefficients' five-sets. Each distinct set intersects it in at most one anchor (the Moore graph has no four-cycles), so at least five negative columns are required. Apply the same argument with signs exchanged. This is linear independence of every nine, not a claim about the rational rank of the entire 45×90 bank.

If a dependence uses precisely ten columns, there must be five on each sign. Each positive block meets every negative block once, and the five intersections exhaust its anchors. The same holds in reverse. Consequently sets on either side are disjoint: an anchor shared by two positive blocks would lie in a negative block and repeat that negative block's intersection with the positive family at one address. Thus there are 25 anchors in a genuine five-by-five transversal. At each anchor exactly one positive and one negative coefficient meet, so all ten coefficients have equal absolute value. Conversely such a transversal supplies a dependence by subtracting the two partitions.

Accordingly nine erasures are guaranteed by the shared linear equation alone, and the first possible rank obstruction at ten has a named geometry. We are **not** claiming that this obstruction occurs in every equality word, nor that it defeats the full nonnegative decoder at ten; the still-known values and graph constraints may resolve it. No nonexistence assertion is made.
