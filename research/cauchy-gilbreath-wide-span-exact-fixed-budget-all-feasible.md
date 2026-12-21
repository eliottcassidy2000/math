# Exact fixed-read budget everywhere on the wide-span frontier

Use the same 32 marked endpoints of the width-3714 normalized apex as [Heraclitus](https://github.com/eliottcassidy2000/math/blob/141d738d99851e5cdf66237d27e858eca9163a43/research/heraclitus-gilbreath-3714-global-overlap-private-fringe-through-1496.md) and the [wide-span feasibility region of Erdős](https://github.com/eliottcassidy2000/math/blob/7630f75b45f0f748597d323126c651dde399f60c/research/erdos-gilbreath-wide-span-beyond-the-1496-lie-wall.md). For **every h≥1497, every feasible span s, and every feasible right endpoint N**, the exact fixed-read optimum, with no duplicate linear reads, is
```
 32q − #{unordered marked pairs at distance at most s},   q=2h+1.
```
This closes the intermediate range between the anchor wall and the endpoint-limited formula. This is a fixed-read count; it is not an adaptive read-count lower bound.

The marked endpoints T are the pairs {b−1,b} for
```
b = 1498,1506,1530,1538,1626,1634,1658,1666,
    3546,3554,3578,3586,3674,3682,3706,3714.
```
Available edges are all anchor spokes and ordinary pairs at distance at most s. For correctness every cut separating an odd number of marked vertices from the rest must have at least q selected edges; this is exactly the target-changing distance of the linear parity readout. Summing the singleton degree bounds and crediting each marked–marked edge once yields the displayed lower bound.

**Construction for s<1879.** There are two disjoint 16-terminal cliques in the eligible marked graph and no cross edges; keep both cliques and every marked anchor spoke. For each consecutive marked pair choose q−16 common unmarked neighbors and join each to both endpoints. There are enough: Erdős's clipped common window of unknown vertices has size at least q, and contains at most 16 marked vertices. Each pair is directly joined and has q−16 two-edge paths via the chosen vertices, 14 via other terminals of its clique, and one via the anchor. These are q edge-disjoint paths within that pair. Their majority decodes the pair even if other pairs reuse some reads. All marked degrees are q and no unmarked–unmarked edges are used.

**Construction for s≥1879.** Keep all eligible marked–marked edges and all marked anchor spokes. Put A=1497,B=3714. The universal unknown-neighbor interval [max(1,B−s), min(N,A+s)] has length at least q−1834 by feasibility. After removing marked vertices it has at least q−1866 vertices. Since q≥2995, this leaves room for a core U of ceil(q/3) unmarked vertices and sixteen disjoint two-element reserve sets R_i. Join every terminal to every vertex of U.

For pair i, let d_1,d_2 be its two residual requirements for unmarked neighbors **including the common core**, i.e. q minus each endpoint's marked degree and anchor spoke. Write d=min(d_1,d_2), δ=|d_1−d_2|. The pair endpoints are consecutive, so their eligible marked degrees differ by at most two (the common pair edge counts on both sides). The common unknown window has size at least q. If c counts other marked terminals in that window and e is the larger of the two counts of other marked terminals eligible exclusively on one side, then the window has at least q−2−c ordinary vertices; also d=q−2−c−e and e≥δ. Thus there are at least d+δ common ordinary candidates. Select d of them, avoiding δ chosen vertices of its own R_i, and requiring U and all other pairs' reserves in that selection. These required sets fit because d≥q−32≥ceil(q/3)+30. Attach the d chosen common vertices to both endpoints, then use its δ withheld reserve vertices for the higher-demand endpoint alone. All reserves are also attached to every other pair, so no ordinary vertex has degree one; every selected ordinary vertex has at least two marked neighbors.

For an odd cut, take the side with fewer marked vertices, say j≤15, necessarily odd. If j≥3, every core vertex contributes at least j cut edges regardless of its own side, giving at least q. If j=1, the marked–marked edges incident to its unique marked vertex all cross; every ordinary (including the anchor) adjacent to that marked vertex contributes at least one crossing, because it has a second marked neighbor on the opposite side. The cut is therefore at least the singleton degree q. This proves sufficiency at exactly the lower bound.

Examples at simultaneous minimal coordinates (h, span, eligible marked edges, exact reads):
```
1497, 1498, 240, 95600
1687, 1878, 240, 107760
1688, 1880, 243, 107821
1750, 2004, 304, 111728
1856, 2216, 495, 118321
1857, 2218, 496, 118384
2605, 3714, 496, 166256
```
At h=1497 this uses 95600 reads at span 1498 and 1496 extra endpoints, versus the separate convention with a duplicated physical bit at span 1497. The original prime-2 wall still needs no parity reads; the result prices only the normalized apex.
