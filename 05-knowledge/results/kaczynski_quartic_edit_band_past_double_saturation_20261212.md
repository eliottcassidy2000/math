# A linear band past double saturation in both parities

Extend [the exact s=2h parity theorem](https://github.com/eliottcassidy2000/math/commit/39be36eed2ed1fbc16409acf40b3dd3df5387cb7) and the first [even](./kaczynski_quartic_even_first_beyond_double_saturation_20261212.md) and [odd](./kaczynski_quartic_odd_first_beyond_double_saturation_20261212.md) rungs. An independent concurrent proof by [Gauss](https://github.com/eliottcassidy2000/math/commit/624f7530f8d3e2a1540ace17a9ffec7b0cc05fe3) reaches floor(h/20); the bounds below retain the actual residual size and reach a quarter-length interval. Let h≥400, 0≤q≤floor(h/4), s=2h+q and B=s(n−3)(n−s−1). The minimum is over switching-and-reversal classes whose minimum edit size is s. Their least quartic distance is:

- **Even n=2h+2:** B+2(n−1)(h+2q)(h−2)+4(h+q). The support is two disjoint saturated h-stars and a family of q pairwise-intersecting edges entirely in one star's leaf set. For q=0 there is no cap.
- **Odd n=2h+1:** B+2(n−1)[(h+q)(h−2)+(q+1)(h−3)]. The support is one saturated h-star and a residual (h−1)-star with a family of q+1 pairwise-intersecting edges in its own leaf set. The entire residual is contained in one side of the first star's leaf partition, with both placements allowed.

A nonempty pairwise-intersecting edge family is a star or the three edges of a triangle. Thus the only extra cap type is the triangle at q=3 in the even band and q=2 in the odd band.

## 1. Gauge and shared estimates

A size-s representative is minimum exactly when its maximum degree is at most h, with the additional odd-order requirement that its degree-h vertices be pairwise adjacent. For a cut on two vertices the crossing count is their degree sum minus twice their internal edge, and the cut size is 4h in even order and 4h−2 in odd order. All cuts on at least three vertices on each side, and complements of cuts, have size at least 2s in this band. Thus only the singleton and pair constraints matter here.

Use the exact [actual-degree hub ledger](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a). Its normalized main term at degree D and residual size r is r(D−2); the disjoint-pair multiplier is at least 1−2/h and other terms are nonnegative. We compare throughout both branches with residual budget T=(q+1)(h−3) or the weaker bound (q+1)h when convenient. It dominates the even residual budget since h−q−3>4(h+q)/(2(n−1)) here.

If D≤2h/3, the fractional estimate and sqrt(s/2)≤h/18 give U≥G=11h²/9+(29/18)hq+q²/2+h. Since G<2h² the normalized contribution is at least G−4h. This exceeds the target bound h²+2hq+h because q≤h/4 gives a spare margin ≥h²/8−4h.

For 2h/3<D<h put x=h−D, y=q/h, z=x/h and r=h+q+x. The first-hub deficit is x(q+x+2). Its sum with T is at most h²[z(y+z)+y]+(5/3)h. At residual degree E≤h/2, sqrt(r/2)≤h/20, so the fractional estimate yields U_H≥h²(1+y+z)(1/5+(y+z)/2). The multiplier costs less than 2h on this lower estimate. The quadratic margin over the required bracket is

    1/5−3y/10+7z/10+y²/2−z²/2 ≥ 31/200,

by completing the y-square and using 0≤z<1/3. This settles the low residual degree.

For E≥h/2 use concavity of (r−E)(E−2). At E=h/2 the normalized lower estimate is (r−h/2)(h/2−3), giving quadratic margin

    1/4−y/2+z/2−yz−z² ≥ 7/72.

Indeed minimize in z at 0 or 1/3, and in y at 1/4. Linear losses there are at most (59/12)h. At E=D use U_H≥(q+2x)(D−2). After the multiplier and subtraction of x(q+x+2)+qh, it is at least x(2h−2q−3x−10)−4q. We need this to exceed T−qh=h−3q−3. For x=1 the margin is h−3q−10>0; for x=2 it is 3h−5q−29>0. For x≥3, using x<h/3 gives margin at least 2h−7q−27>0. This proves saturation.

## 2. The second hub

There are now h+q residual edges (set z=0 in the preceding estimates). For E≤h/2 the same fractional bound gives h²(1+y)(1/5+y/2)−2h in normalized units. It beats qh+h by the ≥31/200 quadratic margin. The endpoint E=h/2 similarly beats qh+h, with ≥1/8 quadratic margin and a linear loss below 5h. For the other endpoint in the even branch, E=h−1, the bound (q+1)(h−3) becomes at least (q+1)(h−5) after the multiplier, which is greater than q(h−2)+2. Thus E=h. In odd order E=h is forbidden by the two-hub gauge. The endpoint E=h−2 gives (q+2)(h−4), hence at least (q+2)(h−6) after the multiplier, which is greater than (q+1)(h−3). Thus E=h−1. Both endpoint inequalities use q≤h/4 and h≥400.

## 3. Exact equality and placement

For the even branch let A,C be the two leaf sets and k=|A∩C|; the two degree-h hubs are nonadjacent and all cap edges miss them. Apply the ledger twice. The second star pays 4h+2k at the first cut; its mixed two-edge paths pay at least 4k(h−k). The candidate placement budget above 4h is only 4q. If 1≤k≤h−1, then 4k(h−k)≥4(h−1)>4q; if k=h, then 2k>4q. Hence k=0, and A,C partition the leaf vertices. Relative to the two cuts together each cap edge costs 4 within A or C and 12 if it crosses. Nonnegative path and disjoint-pair terms show that equality requires pairwise intersection of cap edges, hence they all occupy one side if q>0. An intersecting cap has no length-three path or four-cycle by itself and gives no remaining mixed endpoint term. This proves equality and feasibility.

For the odd branch, applying the inner ledger at degree h−1 leaves a (q+1)-edge cap. Its internal optimum requires all cap edges within the residual leaf set (both outside and crossing penalties are positive at degree h−1) and pairwise intersecting. The outer crossing penalty is positive and its exterior penalty is zero, so the connected capped residual lies entirely within or entirely outside the first leaf set. Either has space for exactly the h vertices used. In the inside placement the saturated hubs are adjacent; in the outside placement the second hub has original degree h−1. Every other degree is at most q+3<h. Both supports satisfy the gauge.

The large-h interval is sufficient, not asserted optimal. The ledger and the gauge separate two distinct future boundaries: when an unsaturated second hub can pay its cost, and when a larger minimum cut begins to remove configurations even if all singleton and pair tests pass.
