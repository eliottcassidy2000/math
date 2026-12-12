# Clone-stable #151 boundary tests only need three four-site patterns

The [exact clone-stability condition](https://github.com/eliottcassidy2000/math/blob/cd7ac4f8458d05bb8742076db31d4f3236215c9f/05-knowledge/results/hadamard_erdos151_clone_stability_forces_monochrome_type_20261212.md) asks for a red/blue boundary coloring with no monochromatic triangle, in which every induced triangle-free subgraph that is not complete bipartite has monochromatic edges. [A concurrent five-site reduction](https://github.com/eliottcassidy2000/math/commit/9fd88a88829312d347fb24612c049ebfed515e79) shows this can be checked locally. The locality improves to **four vertices, and exactly three shapes**.

On every induced P4, 2K2 or P3+isolated vertex, identify all its edge colors. Take the transitive closure of those equalities, and leave only the nonmonochromatic conditions on the original triangles. That finite test is exactly the clone-stability test. (It remains a sufficient certificate route, not a solution of [#151](https://conjectures.io/problems/erdos151-erdos-151).)

## Why the three shapes generate all equalities

Necessity holds from the larger rule. Conversely, fix a triangle-free induced subgraph U that is not complete bipartite. If there are at least two components with edges, 2K2 compares every edge of one component to every edge of another component. If there is exactly one edge-bearing component and at least one isolated vertex, P3+isolated compares successive incident edges in the edge-bearing component. Hence it suffices to consider U connected with at least one edge.

A connected triangle-free P4-free graph is complete bipartite. To see this, for an edge ab the sets A=N(b), B=N(a) are disjoint independent sets. A vertex outside their union but adjacent to one of them yields an induced P4 going through a,b (choose its one neighbor w in a side and use v,w,b,a or its swap). Connectivity excludes outside vertices. A missing cross edge x,y would give the induced path x,b,a,y, so the join is complete. Thus in our case there is an induced path a–b–c–d in U.

All edges touching this path lie in its equality class. An external vertex v adjacent to one of its vertices attaches an induced P4 by using the appropriate three consecutive path vertices; for a singleton contact at b use v–b–c–d, for a singleton at a use v–a–b–c, with reflections for c,d. A vertex with two contacts has one of {a,c},{a,d},{b,d}, since neighbors on the path are independent. For contacts {a,c} use a–v–c–d, and reflect for {b,d}. For contacts {a,d} use both v–a–b–c and v–d–c–b. These cover both contact edges in each case.

Finally take any edge xy disjoint from the path. If an edge pq on the path has zero cross contacts to x,y, then pq with xy is a 2K2. If it has just one cross contact to them, that is a P4. If neither happens for any pq, the cross contacts to the path at x and y must partition its two bipartition classes: triangle-freeness permits at most one contact from each endpoint of xy to each adjacent pair pq, and prohibits x,y seeing the same path vertex. Then x sees a,c and y sees b,d or conversely. In the first case a–x–y–d is an induced P4; reflect or exchange x,y in the other case. In all cases xy joins the same edge class. This proves the exact locality.

Four is necessary in the sense of using only induced triangle-free type equalities: on at most three vertices every induced triangle-free graph with two edges is P3, which is complete bipartite and imposes no equality.

## Microcosm: five and six sites

A direct labeled replay of the equality-plus-NAE test gives no rejection below five sites. On five sites there are exactly three minimal isomorphism types: a disjoint triangle and edge (10 labeled copies); a triangle with a pendent two-edge path (60); a triangle with two leaves attached to different vertices (60). The 130 rejected cases all collapse an actual triangle to one color class.

The last two collapses illustrate why both the 3+2 shape and its attachment details matter. In the pendent path case, compare the disjoint triangle edge to its outside end edge by 2K2, and compare the two other triangle edges through the attached path by P4. For leaves at different triangle vertices, the path between the leaves is an induced P4, tying its middle triangle edge to both leaf edges. Each of the other triangle edges ties to the nearer leaf by P3+isolated, using the opposite leaf as isolate.

On six sites 14,290 labeled K4-free graphs reject the stable test; 1,140 are vertex-minimal (four isomorphism types), and each rejection still collapses a triangle. That last observation is finite evidence only: the all-order test is the three-pattern equality closure *followed by* triangle 2-colorability, not just a collapsed-triangle check.
