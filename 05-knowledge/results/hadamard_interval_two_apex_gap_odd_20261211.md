# The first post-clique threshold is unattainable over five or more odd colors

Extend [the nine-read cubic obstruction and general gap](https://github.com/eliottcassidy2000/math/commit/d8c515a2e1cc34a40f805a5a596309df5e4d8852). Let q≥5 be odd, with translation gains over the additive cyclic group Z/q. Each simple edge forbids one difference. At most q(q+3)/2 reads cannot obstruct unless a balanced K_(q+1) is present. This raises the lower bound for a genuinely different obstruction to q(q+3)/2+1; q=3 really can obstruct at the old threshold.

## 1. Two collision pairs

The key graph is K_(q+2) minus the edge AB, with common core C of order q. For an apex, call a core edge active when the triangle through it has nonzero gain sum: one can set the two core colors so their forbidden colors at that apex collide, without violating their core edge. Every nonempty active graph means the corresponding clique is unbalanced. We show that two nonempty active graphs always allow simultaneous collisions.

If the two active graphs admit disjoint edges, prescribe the two internal differences required for the collisions. The free translation between the pairs has at most four excluded values from the four edges across the pairs, so q≥5 leaves a choice. Complete the core greedily. Each apex has a duplicate forbidden color and the apices are nonadjacent.

Assume henceforth that the active edge sets cross-intersect (every A-edge meets every B-edge). First suppose neither graph is a star, meaning no single vertex meets all its edges. If one has two disjoint edges, the other is confined to their four endpoints. Choose core vertex x outside those four. A bad edge xy of the first graph would have to meet every edge of the other at y, violating its non-star property. Thus neither graph has an active edge incident to x. The two apex offset rows then differ by a single constant, since their prescribed core difference on every xy agrees. So their active graphs coincide, contrary to cross-intersection and the disjoint pair. If neither has disjoint edges, a non-star pairwise-intersecting edge set must be a triangle. The other graph must then be the same triangle. Again choose x outside it; the offset rows differ by a constant. In this case one collision works for both.

## 2. Resolving the star

Suppose B's active graph is a star centered at c. Gauge B's row to zero by translating each core color; the leaves have zero mutual gains, and the only core constraints not forbidding equality are star edges from c. Set the center color to zero. Choose an active leaf j and give it zero also, producing B's collision. Every other leaf must choose a distinct nonzero color and has at most one additional forbidden nonzero value from its edge to c. Once a few leaves have been precolored compatibly there is always completion: the remaining nonzero palette has one more element than the number of remaining leaves, so greedy works. Write d_i for A's offsets in this frame.

* One active leaf j: if d_c=d_j we are done. Otherwise choose any other leaf x. At least one of d_c−d_x and d_j−d_x is nonzero; give x that color, which is permitted since its edge to c is inactive. This makes A collide.
* At least two active leaves, with two unequal leaf offsets: choose leaves x,y with unequal offsets so some active j lies outside {x,y}. This is automatic if there are ≥3 active leaves. With exactly two, their pair cannot be the only pair of leaves with unequal offsets, since there is a third leaf. After choosing j, prescribe color(y)−color(x)=d_x−d_y. Excluding zero and each leaf's one forbidden value removes at most four possible color(x); q≥5 leaves one. Then complete greedily.
* All leaf offsets equal d: if d=d_c both apices already collide. Otherwise look for a leaf x allowed to take t=d_c−d. Such a leaf must exist, or all star forbidden differences from center to leaf would be t, making A's entire clique balanced. Choose a different active j (there are at least two), prescribe color(x)=t, and complete.

This proves the order-(q+2) claim without assuming anything about the balance of the unmarked core.

## 3. One more vertex

At exactly q(q+3)/2 edges, a vertex-minimal obstruction of order q+3 has degree q everywhere. Its simple complement is therefore a disjoint union of cycles. It has an induced matching of size two: use two components if possible, otherwise use two separated edges of the single cycle, whose length is at least eight. Leave the four endpoints uncolored. Each has one additional non-neighbor outside those four, since the matching is induced and complement degree is two. Greedily color the other q−1 vertices. At least two colors remain at every endpoint. The uncolored graph is a 4-cycle, which is always colorable from two-lists by the earlier even-cycle translation lemma. All smaller orders and edge budgets reduce to the earlier gap theorem, or to the order-(q+2) claim above; larger orders violate the minimum-degree edge budget.

For comparison, an all-zero-gain upper bound is the join of K_(q−3) and the wheel on a pentagonal rim. It is (q+1)-chromatic with clique number q, and has binom(q+3,2)−5 edges. For q=5 the new interval for the first genuine non-clique obstruction is 21 through 23 reads, versus the previously allowed 20 through 23. The cubic 9-read threshold remains exceptional.

## Replay

Companion JS includes order-(q+2) random and concentrated-star instances as well as order-(q+3) complement cycles. The proof handles all gains, not merely these checks.
