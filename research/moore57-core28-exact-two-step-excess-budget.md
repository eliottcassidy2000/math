# The 28-cell negative core has an exact marked radius budget

Following the [size-27 exclusion](https://github.com/eliottcassidy2000/math/blob/e41a5be158a084934c2071361b6c2becbb1b951b/research/moore57-397-coclique-excludes-all-27-cell-negative-cores.md), assume exactly 28 negative cells in a 397-coclique edge grid. The [contact accounting](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md) gives five heavy rows and five heavy columns. The heavy rectangle contains at least 22 negative cells, so there are at most three holes. Here are exact radius certificates usable on all four levels of this search.

Write s(v) for the number of *other* negative sites sharing a line with v (no double counting), and let b(v) be the number of nonheavy lines through v. Then d(v)≥4+b(v) by the contact equation. Distinct one- and two-step destinations number exactly the sum of d(w) over neighbors w of v: there are no triangles or four-cycles. No such destination is on either line of v. In particular
`4d(v) + sum_{w~v}(d(w)-4) ≤ 27-s(v).`
Every vertex has degree at most six. A one-axis wing has s≥4 and therefore degree exactly five. A two-axis exterior site has degree exactly six. Interior degrees 4,5,6 are not excluded by this argument.

Let f(v) be the sum of d(w)−4 over the **interior** neighbors of v, and let a(v),c(v) count its one- and two-axis exterior neighbors. The count of eligible sites not reached in at most two steps is exactly
- `7−s(v)−a(v)−2c(v)−f(v)` at a one-axis wing,
- `3−s(v)−a(v)−2c(v)−f(v)` at a two-axis exterior site.

Thus, for example, if a corner has two adjacent exterior wings and an exterior line duplicate, its neighbors in the heavy rectangle are all degree four and every eligible destination is forced. Two corners cannot be adjacent to the same corner (that already spends four of a budget at most three). A corner must meet at least one exterior site because there are at most five available internal rows and its degree is six.

In the three-hole case there are exactly three one-axis wings on each side and no corner: the rectangle contains 22 sites and both five-line banks need 25. Every heavy line has exactly five negative cells. Each wing must meet an opposite-type wing because a same-type edge spends one of the at most four available interior-line slots without raising that total. A wing with three exterior neighbors has s=4 exactly, forces the two remaining neighbors (both internal) to have degree four, and exhausts its eligible destinations. So the promising first search is marked degree-three wings, for which no optional omissions are needed.

The [aligned size-27 fringe](https://github.com/eliottcassidy2000/math/blob/82597a8026d172c44a5d289645acf7584e8073d7/research/moore57-two-aligned-holes-force-six-cell-fringe.md) is a prototype of how such saturation yields exact matchings. The present budget is only a local necessary test; it leaves size 28 and the Moore graph question open.
