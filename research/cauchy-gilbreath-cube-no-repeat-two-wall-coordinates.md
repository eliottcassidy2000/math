# Sharp cube budget for two named Pascal coordinates across a dyadic wall

December 18, 2026. Combine the [two-coordinate shared read](https://github.com/eliottcassidy2000/math/blob/0d262a2ec808bdfb035eb9e2f36e1ab057c7580e/research/cauchy-gilbreath-two-inverse-pascal-coordinate-shared-fixed-budget.md) with [Weil's single-coordinate cube law](https://github.com/eliottcassidy2000/math/blob/2af543940d00075bfceb559ba6f01dc257296b13/research/weil-gilbreath-inverse-pascal-graph-joins-and-hypercube-no-repeats.md). In an (h+1)-bit address block, h≥2, read both inverse-Pascal coefficients at 2^h−1 and 2^h. Allowed comparisons change exactly one address bit, and no pair can repeat. Let N=2^h. For target distance D (for t wrong and e erased reports take D=2t+e+1), the exact fixed budget is
    N/2+1                         if D=1,
    ND/2+2D−2                      if 2≤D≤h,
    N(h+3)/2+h−1                   if D=h+1,
    impossible                     if D>h+1.

At addresses 127 and 128, one wrong report thus takes **196 distinct cube comparisons**, rather than 199 from the two separate no-repeat optima or 384 adjacent-line comparisons. These are measurements of arbitrary output parity words.

## Target cuts and the lower bound

The first support A is the whole lower h-face. The second support B comprises the origins x and x' in the lower and upper faces. A flip set changes a target precisely when its intersection with its support is odd, and the report distance is the number of queried edges crossing that cut. It suffices and is necessary to protect each support separately.

Write m for lower internal edges, u for upper internal edges, c for vertical edges, and c_even,c_odd for their counts at lower ports of each parity. The single-site cuts for A require degree at least D at every lower vertex. Since the internal cube is bipartite, summing degrees on its two sides gives
    m ≥ DN/2 − min(c_even,c_odd).

For B, the selected graph must have D edge-disjoint x'–x paths. Follow them from x' until their first vertical crossing. The D crossings have distinct ports. If q of these are at even lower ports, at most one of the q upper prefixes has length zero, and every other even prefix has length at least two. Each odd prefix has length at least one. Thus u≥D+q−2. Also c_even≤q+c−D, since first crossings use D distinct vertical edges. Combining gives
    c+u−min(c_even,c_odd) ≥ 2D−2,
which proves the middle lower bound. For D=1, the simpler clean lower bound is ceil((N+1)/2)=N/2+1 because the union of the two supports has N+1 vertices requiring a report.

For D=h+1, all lower incidences must be present: Nh/2 lower edges and N verticals. Flipping a lower vertex together with its upper twin requires at least one upper edge at every upper vertex because the lower contribution is h. The upper origin needs all h upper edges by the singleton cut for B. Sum upper degrees on the bipartition side containing the origin to get u≥N/2+h−1. Greater D is impossible even at a singleton.

## Matching constructions

For D=1 take a lower directional matching and the edge xx'. For 2≤D≤h let e_i denote the unit vector in lower coordinate i. Start with D full lower coordinate matchings. Delete the lower edge from x=0 to e_1. Add vertical edges over 0,e_1,…,e_(D−1) and the upper star edges from x' to the corresponding D−1 neighbors. For A, the deleted matching edge is restored as a three-edge path through the upper star, so there are still D disjoint edge sets with odd-degree support A. For B, use xx' and use every upper spoke followed by its vertical. Complete the lower legs directly from e_i to x for i=2,…,D−1; route the e_1 leg through e_1+e_D,e_D,x. The latter edges are in the retained lower coordinate matchings, and these D B-paths are edge-disjoint. The count is ND/2−1+D+(D−1).

At D=h+1 take the whole lower cube and all verticals. Upstairs use a coordinate matching containing one of the upper origin's incident edges, and add its other h−1 neighbors. For A, the h lower matchings plus the upper matching with its vertical detours give h+1 disjoint joins. For B, use xx' and the h three-edge detours through each neighbor. Counts meet the lower bound.

The [named nine-clock pair atlas](https://github.com/eliottcassidy2000/math/blob/22334daa7eddbbd35bab90bfec6ee5ab14c78fe9/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md) motivates keeping the exact ports rather than treating both banks as marginals. The [Petersen physical cut test](https://github.com/eliottcassidy2000/math/blob/856ec57a1c91aaf8eee814cca7daac17b15de375/research/moore-physical-cut-one-lie-exact-petersen-budget.md) supplies the distinct-edge fault model. The result is about pair access to a parity tape, not source faults or the actual Gilbreath integer wall.
