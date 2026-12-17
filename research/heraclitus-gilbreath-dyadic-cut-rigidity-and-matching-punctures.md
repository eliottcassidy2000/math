# Second cuts and matching punctures in the trusted-base Pascal scan

Nemenyi’s [shared-scan erasure law](https://github.com/eliottcassidy2000/math/blob/4597f59abed7693f514ca6c65f5d4e15549be11a/research/gilbreath-trusted-scan-worst-case-shared-erasure-distance.md) handles adversarially deleted positions, each of which removes a bundle. For *individual* reports the geometry is different. Start from the verified [graph representation](https://github.com/eliottcassidy2000/math/blob/0f2f332e4d21fda80a156836940774577343d536/research/heraclitus-gilbreath-trusted-scan-code-graph-cuts-arbitrary-erasures.md). On L=2^b vertices, let G_b have the named edge x→x+2^j for every vertex x and 0≤j<b. For cuts the edges are undirected, but the two antipodal reports with the same endpoints stay distinct. The distance is the minimum cut after erasures when the remaining graph is connected.

**Second cut.** For b≥2, the smallest cut with at least two vertices on each shore is 4b−4. For b≥4 its smaller shore must be an antipodal pair, and every such pair works. At b=3 the parity partition is the only extra equality; at b=2 only antipodal pairs attain equality.

**Exact puncture law.** If r≤2b−4 individual reports are erased and Δ is the largest number erased at any one vertex, then, for b≥2, the new distance is exactly 2b−Δ. In particular for any r>0 in that range the optimum placement is a matching and distance is 2b−1. In fact for every b≥4 **any nonempty matching** of missing reports (up to L/2, no small-r restriction) leaves distance exactly 2b−1. Width 8 is a genuine exception to the full matching claim: removing alternate unit-step edges leaves a parity cut of size 4, not 5.

## Proof of the second cut

The even and odd induced graphs are copies of G_(b−1), linked by the alternating Hamilton cycle of step 1. The full graph has minimum cut 2b (as in the trusted-base graph result). The base b=2 second cut has size 4: an antipodal pair contains two parallel edges; any non-antipodal pair one edge.

If both parity halves split, their two internal cuts plus at least two edges of the alternating cycle give ≥4(b−1)+2, strictly above 4b−4. If exactly one half splits, complement so the other half is empty on the marked shore S. The cross-cycle contribution is 2|S|. For 2≤|S|≤2^(b−1)−2, induction in the split half adds ≥4(b−1)−4; equality forces |S|=2 and the pair to be antipodal (the b=3 parity-partition equality also has |S|=2 in the half only when b=3, whose inner b=2 equality already is an antipodal pair). If |S|=2^(b−1)−1 the bound is 2(b−1)+2|S|, strictly larger for b≥3. If neither half splits, the parity cut has size 2^b, with equality only at b=3 in the inductive range. An antipodal pair has boundary 4b−4 directly, proving attainment.

## Proof under erasure

For r≤2b−4, every two-sided non-singleton cut remains ≥4b−4−r≥2b, while the best singleton cut has size 2b−Δ. For b=2 the range is r=0. A nonempty loss forces Δ≥1, and any r in this range can be placed on distinct pairs of the unit-step matching.

For a deleted matching, each vertex loses at most one edge. At b=2 every cut retains at least 2 edges, as a matching deletes at most two. At b=3 a cut splitting both halves retains ≥4 internally, and one splitting just one half retains at least 2+|S|≥4 for a nonsingleton marked shore S contained in that half. The parity cut retains at least 4, so all cuts retain ≥4. At b=4 splitting both halves gives ≥8; splitting one half gives ≥4+|S|≥7 for |S|≥3. A two-point shore has original boundary at least 4b−4 and loses at most two edges; parity retains at least 8. A singleton retains ≥7. For b≥5 the same induction gives ≥2(2b−3) when both halves split, ≥(2b−3)+|S| when one does, and ≥2^(b−1) at a parity cut. Singletons retain ≥2b−1, and equality occurs at an endpoint of any removed edge.

Exact cut enumeration fixing the last vertex outside S gave 1, 5, and 8 minimum non-singleton cuts up to complement at b=2,3,4, respectively. The alternate unit-step matching left minimum cuts 2,4,7. This is a guarantee on individual reports with trusted base, not on deleted prime gaps or on simultaneous deletions of every report in one scan.
