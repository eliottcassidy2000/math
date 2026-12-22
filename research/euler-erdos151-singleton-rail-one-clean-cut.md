# Erdős #151: a closed singleton rail can tolerate triangles away from one cut

This extends [Gauss’s closed singleton rail extension](https://github.com/eliottcassidy2000/math/commit/0c19c43d3e772ccbdbcd3a9f8a336593f0bb6d85). Keep its hypotheses: a set S of physical centers partitioned into directed successor cycles, with the full listed marked singleton chart at each center. We use its two-shore coloring of exterior spokes, assign 1 to rim edges and to B–B chords, assign 0 to A–A chords, and orient every remaining chord from its A endpoint to its B endpoint. Such opposite-shore chords are free against the exterior. Assign them 0 in the forward direction of a total vertex order and 1 otherwise. As in the original proof every triangle using only chords is then nonmonochromatic.

**New claim.** The extension from any exterior coloring works if every successor cycle has one rim edge lying in no triangle whose other two sides are both free chords. Arbitrarily many other rim triangles are allowed.

Proof. A center triangle using a rim has exactly one rim, say u→v with third site x. At receiver v, x lies on shore A, since x is adjacent to predecessor u. If vx is A–A it already has color 0. Otherwise vx is free and directed v→x. At x, u and v are adjacent in the reduced bipartite link (both edges from x are chords), so u has type A at x. Now ux either has color 0 as A–A, or is free and directed x→u. Thus the only dangerous triangle is an oriented free path v→x→u returning against the rim. If v precedes u in the total order, at least one arrow of this free path goes forward, and the triangle is legal.

Choose one clean rim per successor cycle. Delete those edges from the ordering requirements (not from the graph) and require the reverse order v before u for every remaining rim. These requirements are a union of directed paths and hence have a total extension. Triangles over those rims are legal by the preceding paragraph, and triangles over clean rims already contain A–A chords. This proves the claim, with no cycle length restriction. A more general sufficient condition is an order in which no dangerous triple appears as u<x<v. That condition is exact for the fixed two-shore and order coloring described here, not necessarily for every repair.

This is a reduction for the K4-free triangle selector, not a proof of #151. The next residual case has a two-free-chord return at every rim on at least one rail cycle.

## Archive dictionary

* [Staircase strip decomposition](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94): cutting one seam allows a total order on the remaining pieces.
* [Petersen named partner contrast](https://github.com/eliottcassidy2000/math/commit/2c5e646f26d57ace1738e4fd3251671d1e07e31b): keep the actual two endpoints of each return; the sign depends on the direction of the named path, not just on triangle count.
* [Farey terminal cut](https://github.com/eliottcassidy2000/math/commit/29060c5b559fc9e9de8f6d341718b2ec8e3629ca): the seam can be placed at one safe port while the rest of the interface stays ordered.
