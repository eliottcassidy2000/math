# A linear band past double saturation in both parities

Extend [the exact s=2h parity theorem](https://github.com/eliottcassidy2000/math/commit/39be36eed2ed1fbc16409acf40b3dd3df5387cb7) and the first [even](./kaczynski_quartic_even_first_beyond_double_saturation_20261212.md) and [odd](./kaczynski_quartic_odd_first_beyond_double_saturation_20261212.md) rungs. Let h≥400, 0≤q≤floor(h/40), s=2h+q and B=s(n−3)(n−s−1). The minimum is over switching-and-reversal classes whose minimum edit size is s. Their least quartic distance is:

- **Even n=2h+2:** B+2(n−1)(h+2q)(h−2)+4(h+q). The support is two disjoint saturated h-stars and a family of q pairwise-intersecting edges entirely in one star's leaf set. For q=0 there is no cap.
- **Odd n=2h+1:** B+2(n−1)[(h+q)(h−2)+(q+1)(h−3)]. The support is one saturated h-star and a residual (h−1)-star with a family of q+1 pairwise-intersecting edges in its own leaf set. The entire residual is contained in one side of the first star's leaf partition, with both placements allowed.

A nonempty pairwise-intersecting edge family is a star or the three edges of a triangle. Thus the only extra cap type is the triangle at q=3 in the even band and q=2 in the odd band.

## 1. Gauge and shared estimates

A size-s representative is minimum exactly when its maximum degree is at most h, with the additional odd-order requirement that its degree-h vertices be pairwise adjacent. For a cut on two vertices the crossing count is their degree sum minus twice their internal edge, and the cut size is 4h in even order and 4h−2 in odd order. All cuts on at least three vertices on each side, and complements of cuts, have size at least 2s in this band. Thus only the singleton and pair constraints matter here.

Use the exact [actual-degree hub ledger](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a). Its main term at hub degree D with r residual edges is r(D−2) when dividing the distance beyond B by 2(n−1); the disjoint-pair multiplier is at least 1−2/h and all additional placement terms are nonnegative. The two proposed normalized totals are no more than (h+q)(h−2)+(q+1)h. If D≤2h/3, the fractional estimate U≥s((s+1−D)/2−sqrt(s/2)) gives U≥11h²/9+h: s≥2h and sqrt(s/2)≤h/18. After the multiplier this exceeds either target.

For 2h/3<D<h put x=h−D and r=h+q+x. The first-hub deficit compared with (h+q)(h−2) is x(q+x+2). At residual degree E≤h/2 the fractional estimate gives U_H≥h²/5 (sqrt(r/2)≤h/20). The same lower bound holds at the endpoint E=h/2 of the concave estimate (r−E)(E−2), because it is at least h²/4−h. After the multiplier the bound beats the deficit plus (q+1)h: the latter is at most (13/90)h²+(5/3)h. For the other endpoint E=D, the estimate is (q+2x)(D−2). After the multiplier and subtraction of the deficit and qh, it is bounded below by

    x(2h−2q−3x−10)−4q.

For x=1 this is 2h−6q−13>h. For x≥2 use x<h/3 to bound it below by 2h−8q−20>h. Thus the first hub saturates in both parities.

## 2. The second hub

There are now h+q residual edges. In even order if E≤h−1, either the fractional lower bound h²/5 applies, or the concave estimate between h/2 and h−1 has endpoint bounds h²/4−h and (q+1)(h−3). After the multiplier these exceed the even residual target q(h−2)+4(h+q)/(2(n−1)); for the second endpoint use (q+1)(h−5)>q(h−2)+2. Thus E=h.

In odd order, E=h would force two nonadjacent saturated original hubs, since adjacency would raise that residual center above degree h. This is forbidden by the gauge. If E≤h−2 the same proof uses endpoint (q+2)(h−4) and the inequality (q+2)(h−6)>(q+1)(h−3). Thus E=h−1.

## 3. Exact equality and placement

For the even branch let A,C be the two leaf sets and k=|A∩C|; the two degree-h hubs are nonadjacent and all cap edges miss them. Apply the ledger twice. The second star pays 4h+2k at the first cut; its mixed two-edge paths pay at least 4k(h−k). The candidate placement budget above 4h is only 4q. If 1≤k≤h−1, then 4k(h−k)≥4(h−1)>4q; if k=h, then 2k>4q. Hence k=0, and A,C partition the leaf vertices. Relative to the two cuts together each cap edge costs 4 within A or C and 12 if it crosses. Nonnegative path and disjoint-pair terms show that equality requires pairwise intersection of cap edges, hence they all occupy one side if q>0. An intersecting cap has no length-three path or four-cycle by itself and gives no remaining mixed endpoint term. This proves equality and feasibility.

For the odd branch, applying the inner ledger at degree h−1 leaves a (q+1)-edge cap. Its internal optimum requires all cap edges within the residual leaf set (both outside and crossing penalties are positive at degree h−1) and pairwise intersecting. The outer crossing penalty is positive and its exterior penalty is zero, so the connected capped residual lies entirely within or entirely outside the first leaf set. Either has space for exactly the h vertices used. In the inside placement the saturated hubs are adjacent; in the outside placement the second hub has original degree h−1. Every other degree is at most q+3<h. Both supports satisfy the gauge.

The large-h interval is sufficient, not asserted optimal. The ledger and the gauge separate two distinct future boundaries: when an unsaturated second hub can pay its cost, and when a larger minimum cut begins to remove configurations even if all singleton and pair tests pass.
