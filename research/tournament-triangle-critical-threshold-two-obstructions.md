# At n=3q, exactly two switching geometries can be hidden completely

The [all-order puncturing theorem](./tournament-triangle-omission-threshold-all-orders.md) says every cap-q omission bank keeps positive designed distance when n>3q. At the boundary n=3q, one can classify **all** nonzero switching classes whose whole triangle syndrome has edge degree at most q and hence can be hidden by a cap-q bank:

1. Three shores of size q, with exactly the transversal triangles active.
2. Only for even q=2h: the six-point projective-plane triangle design, blown up by h points at each of its six sites. Active triangles have three distinct sites and form one of its ten faces.

Thus the tripartite example is the only critical obstruction at odd q. At even q the second obstruction is literally the [Petersen five-flag repair](./project-zeros-unpaired-simplex-design-tetrahedron-projective-plane.md), with its balance point restored. Classification is up to vertex relabeling, and the triangle syndrome determines the switching class.

## What saturation forces

On four vertices, the number of active triangles is even. Fix any active abc. For each x outside it, at least one of abx, acx, bcx is active. Thus the sum of active degrees at ab, ac, bc is at least n. All three degrees are at most q and n=3q. Equality forces all three to have degree q, and exactly one of the three triangles through each outside x to be active. This works at every active triangle, so each pair has degree either 0 or q, and no four vertices support four active triangles.

Mark an arbitrary anchor a and choose the switching representative isolating it. The graph H on the remaining vertices has edge xy iff axy is active. Every nonisolated vertex has degree q, by the saturation just proved for the pair ax. H is triangle-free: a graph triangle in H would give four active triangles with a. H has no induced two disjoint edges, since on those four vertices each triangle would have exactly one support edge, giving four active triangles again. H is nonempty, because a vanishing anchor chart gives zero syndrome everywhere.

## The tiny classification of H

If H is bipartite, the neighborhoods of any two vertices in the same part must be nested; incomparable neighborhoods exhibit an induced pair of disjoint edges. Among nonisolated vertices all degrees equal q, so the neighborhoods in each part coincide. Thus the nonisolated graph is K_(q,q). The isolated vertices together with a supply the third shore of size q, and the syndrome is tripartite transversal.

Otherwise the shortest odd cycle is induced and must be a pentagon: triangles are forbidden, and any induced odd cycle of length at least seven contains an induced pair of disjoint edges. Any vertex of H outside this pentagon can have at most two neighbors on it, and one neighbor is impossible: its edge to that neighbor and the opposite pentagon edge would be an induced disjoint pair. A vertex with no pentagon neighbor is isolated, because any neighbor has ≤2 cycle neighbors, which cannot cover all five cycle edges, and an uncovered cycle edge would give the same contradiction.

Each nonisolated vertex now has the two pentagon neighbors of a unique pentagon site (including the five cycle vertices themselves). Within one group or between nonadjacent groups there is no adjacency, because such vertices share a pentagon neighbor. Between adjacent groups all edges occur: if x in group i and y in group i+1 were not joined, the edges from x to site i−1 and from y to site i+2 would be an induced disjoint pair. Therefore H is a pentagon blow-up. Writing successive group sizes s_i, regularity gives s_(i−1)+s_(i+1)=q. This recurrence around the five-cycle forces all s_i=q/2=h. Since n=6h, the isolates together with the anchor form a sixth group of size h. The active triangles on the six quotient sites are those through the anchor and a pentagon edge, plus those not through the anchor that contain exactly one pentagon edge. These are precisely the ten faces of the projective plane design; a triangle repeating a site has even support and is inactive.

Conversely in the first construction every edge between different shores lies in q active triangles. In the projective-plane design every pair of sites lies in two faces, so every pair across sites has 2h=q active triangles (within-site pairs have none). Both are therefore deleted by cap-q omission banks.

The boundary theorem now distinguishes a bipartite extremum from an actual projective/Petersen extremum rather than treating the equal cutoff as a numerical echo. No arithmetic descent follows.
