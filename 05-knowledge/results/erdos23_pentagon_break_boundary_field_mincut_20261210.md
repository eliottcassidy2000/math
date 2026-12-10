# Break-dependent pentagon cuts with boundary fields

This extends [the conditionally fair signed cut](https://github.com/eliottcassidy2000/math/commit/40f11d8e6a19e85029a90ec26a0a189fd248aaf8) for [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23?mode=counterexample). A break fixes the coloring of the five core classes. Give each weak outside vertex a designated pair of nonconsecutive anchor classes. An active vertex has anchors of opposite colors, so may take either color. Fix all inactive vertices to their forced color; other prescribed vertices can also be fixed. Do not require fair marginals for the active anchor choices.

## Exact cut with boundary fields

If the active induced graph is bipartite, its best completion can be found by an ordinary minimum s–t cut. Write eta_v for one proper 0/1 coloring of the active graph, x_v for the final chosen color, and y_v=x_v xor eta_v. Then an active edge is uncut in the original coloring exactly when its y endpoints differ. Give that edge unit cut capacity. Let d_v(i) count the neighbors of v among all vertices already fixed to color i, including every core neighbor and all inactive outside neighbors. Add unary cost d_v(y_v xor eta_v), implemented by edges to the two terminals. Edges with both endpoints fixed contribute a constant and do not enter the network.

This is exact even when the optimal cut sacrifices active edges to improve the boundary. It needs neither a common coin nor conserved one-vertex marginals. In particular one can evaluate all five cuts and keep the cheapest. There is also an elementary savings certificate: in each active connected component keep all active edges cut and take the more favorable of its two orientations. Compared with the fair common-coin baseline this saves exactly
\[
 \tfrac12\Big|\sum_v(-1)^{\eta_v}(d_v(0)-d_v(1))\Big|
\]
on that component. The field difference is necessary: one shared boundary edge can make the fair marginal suboptimal even when each active vertex has balanced core loads.

## Boundary-coherent case and a larger structured range

Assume all b outsiders have exactly their designated two core classes as permitted support, with identical load on the two (possibly zero) and load at most m/2. Assume the active induced graph is bipartite for every break and that each active connected component admits an orientation cutting all edges to the inactive outsiders. The latter means a single parity constraint per boundary neighbor on the orientation of that component; they must agree. A matching on the outside vertices always meets these two requirements. Under these hypotheses the cost to the core is independent of the active orientations and averages at most mb/5. Choose component orientations so that every outside edge with at least one active endpoint is cut.

Write E_= for the edges of the same anchor-pair type, E_d for those of disjoint types, and E_i for those of distinct intersecting types, as in the signed-cut note. The five-break table now gives deletion probabilities 3/5, 0, and 1/5, respectively. Indeed identical pairs are inactive together with the same forced color on three breaks; disjoint pairs, when both inactive, have opposite colors; intersecting distinct pairs are both inactive only once, and then have the same forced color. For instance a single edge of intersecting types {0,2} and {2,4}, with half loads and disjoint halves in the common class 2, has outside charge 1/5 instead of the fair-marginal optimum 3/5, with identical core charge. The complete balanced core realizes this triangle-free control.

If at least half the outside edges are of disjoint types, the outside cost averages at most 3e_out/10, hence at most 3b²/40 by Mantel. With D missing permitted core edges, the total deletion bound is
\[
 m^2-D/5+mb/5+3b^2/40.
\]
It is at most (5m+b)²/25 for b≤40m/7, with no further limit on D. This range assumes balanced two-class loads and coherent active boundaries. The exact min-cut rule, by contrast, still applies to unbalanced loads and conflicting boundaries whenever the active graph is bipartite; it evaluates their true price rather than presuming that both endpoints can see a fair coin.
