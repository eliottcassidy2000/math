# Exact budget frontier for two-stage marked translation repair

[Gauss's detour theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f99be7b091ce0860d3130ab84173fdcc2814b6ac/research/gauss-project11-radial-repair-geodesic-detour.md) requires the first repair to be nearest and finds total cost 560, versus direct cost 500 over F32. Allowing a larger first-stage budget gives an exact frontier. A geodesic of total length 500 is possible **if and only if the first stage may spend 450 edits**. More generally the minimum total when the initial stage can spend at most B is

    560 − 5 min(12, floor((B−390)/5)),   for B≥390,

and no first repair is possible below 390. The whole frontier uses one starting radial map, one first matching, and one directly optimal final repair.

## The local trade and why a majority suffices

On each binary coset use Gauss's corrected labels v_d and the chosen matching. Fix the final constant label a. Let D_a count original entries not equal to a, f count the initially bad edges of the matching, and J_a count bad edges with neither endpoint a. The nearest-style strategy costs f in the first stage and D_a+J_a total. On an edge counted by J_a, there are two undominated alternatives:

* retain one endpoint at stage one, at costs (1,2) for the two stages;
* set both entries to a immediately, at costs (2,0).

Thus spending one extra edit early saves two late edits, for one net saved edit. The first edit that used to be overwritten is the named resource. On a bad edge already containing a, choose a at the nearest cost one. On a good edge, wait to change it if necessary: advancing that change cannot save any total cost. These are all possibilities after discarding choices dominated in first and total cost.

A majority label has J_a=0 or 1, independent of tie choice (check the multiplicities 4,31,22,211,1111 as in Gauss's law). Any nonmajority label raises D_a by at least one, so even its direct distance cannot beat the majority nearest-style total D+J. Thus allowing a nonmajority label never improves this two-objective frontier: return to a majority and use no extra first-stage budget on that coset if needed. The same observation works on a coset orbit, multiplying costs by its size.

For a general odd Frobenius clock, work on orbit representatives, with each surcharge coset orbit assigned its size as the weight. First-stage cost is f plus the total weight of the orbits on which the missing-label edit is advanced. Total cost is D+J minus the same weight. The exact reduction at extra budget s is therefore the largest subset sum of those orbit weights ≤s, not an unrestricted divisible budget. This marked packing constraint is the same one that separates a nearest local repair from a globally cheapest path in the atlas.

## Sharp F32 frontier

For the order-five Frobenius on F32², every binary coset other than the pinned one has orbit size 5. Indeed a stabilized coset would carry a translation of order dividing 2, while the stabilizer has odd order; it would thus be fixed pointwise, and the fixed points are the binary plane. Every permissible extra edit on the surcharge is consequently a full packet of five.

Gauss's exact census gives D≥500, f≥390 and D+J≥560 across the 480 radial maps and three first directions. For any route with first-stage budget B, these bounds imply total cost at least `max(500,950−5 floor(B/5))`: each net saved detour edit needs at least one first-stage edit beyond f. Below B=390 there is no feasible first step. The census witness (3,2,1,1,1,0), using first direction 2, has (D,f,J)=(500,390,60). It has exactly twelve surcharge coset orbits. Advancing on any m of them gives first-stage cost 390+5m, second-stage cost 170−10m, and total 560−5m, for m=0,…,12. This attains the lower bound at every budget and makes the terminal pair (450,50) explicit. Throughout, first and final maps retain their pins, and the final map may be kept fixed.

This is exact Hamming geometry with no polynomial degree bound on the repairs. It does not construct a degree-30 retraction or an integral descent map.
