# Sharp total path length for fixing the cut and constant phases

The [projective-plane phase theorem](https://github.com/eliottcassidy2000/math/blob/03928eb409a7a367adb29ba213ae0f5994d6b462/research/littlewood-projective-plane-hexagon-saturation-all-orders.md) reduces the integral ambiguity of trusted shortest-cycle data to a half-cut and a global third-constant. Supplement with fixed simple paths of length two or three. A read is the sum modulo 1 (relative to a common reference). Count path length with multiplicity across reads, not distinct physical edges touched.

For a projective plane of order q≥2 write n=q²+q+1. The minimum read counts for clean / one flagged erasure / one wrong report are 2n−1 / 2n / 3n. The matching **minimum total lengths are 4n−1 / 4n+2 / 6n+3**, respectively. Each pair of minima is attained by one bank. In Heawood these are 27 / 30 / 45 rather than the 49 obtained for one wrong report by taking all seven rungs of a 7-prism.

## Lower bounds

A difference of two phases reads (s_u+s_v)/2 + l·j/3 modulo 1 on an l-edge path from u to v, with vertex bits s and ternary phase j. The two summands cannot cancel. When j=0 its support is exactly the endpoint-graph cut. Thus the endpoint graph must have edge connectivity at least k=1,2,3 respectively. This requires at least 2n−1 edges for k=1 and kn for k≥2 by the degree sum. The shore cut requires at least k cross-shore probes, each of cost three rather than two. These bounds give the three minimum costs, even for multigraphs of named reads.

## Constructions on the actual plane

Any two vertices on the same shore share a length-two path. A nonincident point and line admit a length-three path by choosing any point on the line and joining the two points. The bipartite nonincidence graph is q²-regular, so Hall supplies any required subset of a perfect matching for the portal edges.

* Clean: take spanning trees on the two complete same-shore graphs and one cross-shore portal edge.
* One erasure: use full same-shore paths with endpoints at two chosen portals per shore, then join corresponding endpoints by the two matching edges. This is one spanning cycle.
* One wrong read: on each shore take a circular prism on n+1 vertices (two (n+1)/2-cycles and their matching). Delete one vertex. Assign its three former neighbors to the three portals. Join corresponding portals by the three cross-shore matching edges. The result is cubic and 3-edge-connected.

For the last claim the original prism is 3-edge-connected: if both rings are split their cuts supply at least four edges; if exactly one is split it supplies two and a matching edge crosses; otherwise every matching edge crosses or the cut is trivial. In the splice, a partial shore supplies at least two internal cut edges: if a are internal and t of the three deleted spokes cross for one placement of the deleted vertex, a+t≥3 and a+3−t≥3. If both shores are partial, the total is already four. If only one is partial and a=2, t is one or two, hence at least one matching edge crosses regardless of the other shore's orientation. Finally the full-shore cut uses three portal edges.

This handles binary differences by connectivity. Any nonzero third-phase difference changes every length-two reading, even after changing the cut bits, so all three banks also meet the required distance for the ternary part. This revises the **physical length cost** without changing the read count from the usual prism bank. It does not address cancellation of the fixed prime signs.
