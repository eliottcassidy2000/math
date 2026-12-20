# One extra pair panel changes two-name conditioning from quadratic to linear

Keep the empty panel and n−1 singleton panels, omitting the same singleton r. With one extra pair panel above the [square incidence budget](https://github.com/eliottcassidy2000/abstract-structures/blob/6e33f1c3aab3def802728f3a39d2fca32d2273ff/abstract-concepts/gilbreath-two-name-panel-optimal-quadratic-conditioning.md), for n≥6 and 0<p<1 the optimal linear sup-norm inverse lies between (n−2)/p² and (3n−8−2p)/p². This is an order-sharp comparison for deterministic synthetic two-name inclusion moments only.

## Opening the right triangle

Leave n−1 pairs unread: let their graph be a star at r with k=(n−1) mod 3 leaves and disjoint triangles on the other vertices. Solve α_i+α_j=1[ij=e] on unread pairs for each target edge e. By the linked row formula, in units of p² and writing T=Σα_i, q=α_r and e_i for the endpoint indicator, the empty coefficient simplifies to
```
1+(1−p)T + (n−2p)(n−2−p)q − (n−2p)e_r.
```
The measured singleton at i≠r has coefficient (n−2−p)(α_i−q)+e_r−e_i. The read-pair absolute contribution is Σ_{i<j}|α_i+α_j|−1. These hold without uniqueness of α.

For an unread triangle edge set α=1/2 at its endpoints, −1/2 on its third vertex, zero off the triangle. Summing the three coefficient budgets gives 3n−8−2p. For a star edge set q=1/(n−2−p), α=1−q on its target leaf, −q on its other leaf if any, and zero elsewhere. All singleton coefficients outside the star vanish. The scaled costs are 2n−4−2p for k=1 and 2n−3−2p+(n−6+p)q for k=2. Read-pair rows cost no more than max(4,2n−2−2p) in scaled units, by substituting y_r=(n−2p)y_empty−Σ_{i≠r}y_i when needed. No row costs more than the triangle row at n≥6.

When 3 divides n, this adds exactly one read to the disjoint-triangle design: the edge *opposite* r. Opening another triangle instead leaves the r triangle intact. For an edge target there, every decoder has |α_r|=1/2 and vanishing α on all other intact triangles. The singleton contribution alone is then Ω(n²) because n−6 vertices lie on those other intact triangles. Placement, not just budget, matters.

## Lower bound

Any linear row for unread uv can be expressed using the total edge sum, the incident sums and the read pairs. Absorb the total into half the sum of incident sums. The recovered edge forces α_u+α_v=1 and α_i+α_j=0 on other unread pairs; the read-pair coefficients are −(α_i+α_j) in units of p². To lower bound their absolute sum, average α over permutations of all other names and interchange of u,v. The full pair sum is convex. For the averaged vector, with m=n−2 other vertices all at t, the full sum is
```
1 + 2m|1/2+t| + m(m−1)|t| ≥ 1+m
```
by the triangle inequality (m≥3). Removing the target edge gives m. Thus the norm bound holds regardless of unread graph, without assuming the displayed construction is minimax.

This gives a precise example of the odd-cycle versus marked-tree distinction in the earlier tournament discussion: one keeps the same binary pair layer, but moving the new read to the edge opposite the root changes the cost by an entire order of growth.
