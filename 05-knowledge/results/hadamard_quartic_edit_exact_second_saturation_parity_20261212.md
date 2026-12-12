# Exact quartic edit profile at second saturation

Put h=floor((n−1)/2), take s=2h, and write W₀=s(n−3)(n−s−1)+2(n−1)h(h−2), the formal continuation of the [second-star profile](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a). For h≥400 the exact answer is
```
n even:  min w₄ = W₀ + 4h;
n odd:   min w₄ = W₀ + 2(n−1)(h−3).
```
For even order the optimizer is two disjoint h-edge stars. For odd order, take an h-edge star and, on its h leaves (or on the h vertices entirely outside it), place an (h−1)-edge star with one additional edge between two of its leaves. These describe all optimizers up to the support equivalences.

The parity split is not just a coefficient change: in odd order the two disjoint saturated hubs are not in a minimum switching representative. Their two-vertex cut exposes 2h support edges on a cut whose half-capacity is 2h−1.

## Exclude unsaturated hubs

Use the same actual-hub and fractional edge-assignment bounds as in the linked profile. For D≤2h/3 the disjoint-pair margin at s=2h is at least h²/3−2h sqrt(h), more than enough to beat an extra normalized penalty h−3 after multiplying by (n−5)/(n−1)≥1−2/h.

Otherwise put x=h−D with 1≤x<h/3 and r=h+x. The hub term falls below h(h−2) by x(x+2). We show the residual payment is larger than x(x+2)+h−3, which excludes both possible parity optima. If its maximum degree E≤h/2, the fractional bound on the residual gives U_H≥r((r+1−E)/2−sqrt(r/2))>0.19h², since h≤r≤4h/3 and h≥400. This suffices after multiplying by 1−2/h. If E≥h/2 use the concave lower bound (r−E)(E−2) at the endpoints h/2 and D. The first gives at least (h/2)(h/2−2), again sufficient. At E=D the bound is 2x(h−x−2). The margin
```
(1−2/h)·2x(h−x−2) − x(x+2) − (h−3)
```
is concave in x on [1,h/3] and positive at both endpoints for h≥400. This proves the exclusion.

## Saturated hub: parity becomes a feasibility constraint

Use the ledger at D=h and write H for the h residual edges. If H is not a star then U_H≥h−3. More precisely if E≤h−2 it exceeds the required penalty after multiplication by (n−5)/(n−1): for E≤h/2 use the fractional bound above; for h/2≤E≤h−2 use the concave bound (h−E)(E−2) whose smaller endpoint is 2(h−4). Thus in the odd equality analysis a nonstar must be an (h−1)-edge star plus one edge.

In even order such nonstars cost much more than 4h. If H is an h-edge star its center must be outside the hub leaves because otherwise its original degree is h+1. Each of its edges is then crossing, at cost six, or outside, at cost four; the additional path term is nonnegative. Thus the best cost is 4h, exactly for an exterior star using all h+1 exterior vertices. The two hub degrees are h and the support is a minimum representative: even order allows their two-vertex cut right at half-capacity.

In odd order an h-edge residual star is impossible: its center is either inside (original degree h+1) or outside (two nonadjacent saturated hubs, ruled out by switching). For H an (h−1)-edge star plus one edge not incident to its center, consider how many endpoints of that extra edge are already star leaves:
```
two: U_H=h−3,   P_H=2(h−3);
one: U_H=h−2,   P_H=h−2;
none: U_H=h−1,  P_H=0.
```
There are no four-cycles in H. Thus its contribution 2(n−5)U_H+4P_H is least in the two-leaf case, at exactly 2(n−1)(h−3); the other two cases each cost eight more at odd n. Zero placement cost requires no crossing edge, and this connected H then lies wholly inside or wholly outside. Both placements fit and attain equality. Inside, the saturated hubs are adjacent; outside, there is only one saturated hub. Hence no two-vertex cut reduces these supports. All larger cuts, and complements of cuts, exceed twice the support size, completing the minimum-representative check.
