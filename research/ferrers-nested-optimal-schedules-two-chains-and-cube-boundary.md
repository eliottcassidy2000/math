# Two chain axes admit nested optimal schedules at every depth

[Euler's two-chain corner price](https://github.com/eliottcassidy2000/math/blob/c4cf478f433df87e955b9760d1c2a0961243835f/research/euler-ferrers-two-chains-marked-corner.md) computes the optimum separately at every depth. In fact one ordering attains **all** those optima without replacing any earlier dependency mark. The nested schedules that keep at most one partial Boolean fibre can also be counted exactly.

Let the chain-side lengths be A≤B, and let there be b named Boolean axes, with full fibre size C=2^b. A schedule adds one interior cell at a time, remains a downset, and attains the optimum for its current size. Restrict to schedules with at most one partial Boolean fibre in every prefix. Then the exact number of these schedules is
```
2^(A−1) * T_b^(AB),       T_b = product_(i=1..b) i^(2^(b−i)).
```
Axes are labelled; we do not divide by symmetries. The order of the underlying chain cells has exactly 2^(A−1) choices. The count does not assert that all optimal schedules in the mixed box have a single partial fibre without imposing that restriction.

## Nested rectangle milestones

For each perimeter p from 2 to A+B, its greatest product is achieved by
```
u=min(A,floor(p/2)),    v=p−u.
```
Both sides fit, and the product is maximized because |u−v| is minimized. At odd p=2k+1 with k<A the swapped orientation is also feasible and equally good. These are the only choices: for even p there is one balanced maximizer or the cap forces u=A, and when p is odd at or beyond the cap only one orientation remains.

Let q_p=u v be the successive maximal products. They increase strictly. The maximizing rectangles can be chosen nested: before the cap, each square k×k is followed by either k×(k+1) orientation, and then by the next square. After the cap only the longer side grows. At q=q_p every perimeter-optimal q-cell downset must be a whole maximizing rectangle, since there is no spare area. For q between q_(p−1) and q_p the smallest feasible perimeter is p. Starting from the previous full rectangle, add the new strip in its one downset order. Every intermediate shape has optimal perimeter. Once its first strip cell is present, each remaining new cell of the strip is an interior addable corner, so the partial fibre has the lower quarter-price. At the full rectangle the next strip begins with an axis corner of half-price; no optimum can have an interior hole at that q. This realizes every one of Euler's exact marked-corner prices in a single schedule.

Conversely, a nested schedule through all full-fibre milestones has to visit one of those maximum rectangles at each q_p. Between the milestones the nestedness restricts it to their set difference, which is a strip with one allowed order. Each of the A−1 odd milestones below the cap independently chooses its orientation. Thus there are exactly 2^(A−1) chain schedules.

## Count the schedules inside a fibre

Because at most one fibre may be partial at any stage, each new fibre is filled before another starts. Its own Boolean prefixes must all minimize F. At half the fibre size the equality theorem forces a coordinate (b−1)-cube. As a downset its missing coordinate is fixed at zero. There are b choices of that coordinate; before the halfway point its own prefix is a nested optimum in that face. After halfway the other face must be filled by its own nested optimum (the discount is 1/2 and the recurrence for F is exact). Hence T_0=1 and T_b=b T_(b−1)^2, giving the formula. The choices at different chain cells are independent because all proper predecessors are full when a new cell is started.

For example with two 3-cell chains and two Boolean axes, four chain schedules are possible and each of the nine fibres has two internal orders, giving 2048 nested schedules in the restricted family. Along any one of them the original prefix is retained; the jumps at full rectangles are a change in the price of the next marked corner, not turnover of older reads.

## Projection boundary connection and what is already known

For any chain downset S, its raw visible cost is also |S+{0,1}^r|, since the map from visible points to S is coordinatewise t↦max(t−1,0). Equivalently it is the sum of the cardinalities of all coordinate projections of S: an s contributes once for each subset of its zero coordinates. Thus the unrestricted-chain problem is the vertex boundary in the nonnegative orthant with the Chebyshev-neighbor rule (closed boundary includes S). [Veomett–Radcliffe, Corollary 3](https://arxiv.org/pdf/1202.4204#page=17) already give a nested optimum for that projection sum on the unbounded orthant, so nested existence on a cube is not new: the initial cube-order segments remain inside the cube until its capacity. The two-chain argument above concerns capped *rectangles*, counts the marked schedules with Boolean fibres, and does not claim a box-constrained projection theorem in all dimensions. This distinction matters because the [finite-grid edge boundary](https://digitalcommons.memphis.edu/facpubs/4558/) is a different functional and does not generally admit nested extremals.

The [global single-corner compression](https://github.com/eliottcassidy2000/math/blob/8bf0f8ca6584fd4770a244df77540e4bc8d550f1/research/ferrers-rule90-global-single-partial-fibre.md) and [bounded-basepoint register](https://github.com/eliottcassidy2000/math/blob/d7392dc148807ecab7fe0a325c4dd10a73b7a604/research/bsd-marked-reduction-joint-formal-ladders.md) furnish the common lesson: first keep the named boundary choices, then count which independent refinements can follow it. The proof makes no claim about prime adjacency.
