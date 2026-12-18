# The Petersen two-edge cut between Kuratowski and integral geometry

[Kintali's preprint](https://hexagonmath.org/2612.03660v1) claims the general theorem of integral coordinates and integer edge lengths for simple planar graphs. Neither K5, K3,3 nor Petersen is planar. For these particular objects one can prove the exact deletion criterion and explicitly clear all denominators, independently of the general theorem. This refines the archive's [K5/K3,3/Petersen Bass comparison](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/04-computation/bass_cut_cycle_ramanujan_klein.py): recovering a metric drawing after a named deletion is a different invariant from cut/cycle rank or the regular spectral radius.

## Exact Petersen classification

Use the Kneser model: vertices are pairs in {1,2,3,4,5}, joined iff disjoint. Two deleted edges are one of three types:

- They share an endpoint (30 choices). Repeatedly remove leaves and suppress degree-2 vertices. The reduced graph is K3,3.
- Their endpoints are disjoint and no edge joins the two endpoint sets (15 choices). Again the reduced graph is K3,3. These are exactly two different pair-partitions of the same four ground symbols. For instance 12–34 and 13–24. Indeed a cross adjacency between their pair-partitions on four letters would require identical partitions. Each edge has exactly two such partners, as counted below; hence they form five triple packets indexed by the omitted ground symbol.
- Their endpoints are disjoint and an edge joins the endpoint sets (60 choices). The join is unique by girth five. The reduced graph is the triangular prism. There are four adjacent edges and eight edges at line-graph distance two from each edge: two at each of the four adjacent edges, without duplicates because girth is at least five. The two remaining edges are the no-join partners. This gives the three counts.

Each type is a single S5 orbit. For the middle-edge type, fix a labeled oriented middle edge 12–34. Its unused symbol is 5. The two free choices at each end are the neighbors containing 5 paired with one of the two letters of the opposite pair; swapping the letters within 12 and within 34 acts independently. For the shared-endpoint type the stabilizer of a ground pair acts as S3 on its three neighbors. For the no-join type use the S4 action on the three partitions of the remaining four letters.

Here are named reductions, using bitmasks for the ground pairs as in the computation; adjacency of distinct bitmasks is disjointness. The representatives and cores follow by the stated leaf/suppression rules:
- Delete (3,12) and (3,20): complete bipartite shores (5,9,17) and (6,10,18).
- Delete (3,12) and (5,10): complete bipartite shores (9,17,24) and (6,18,20).
- Delete (3,12) and (5,18): triangles (9,17,6) and (20,10,24), with matching in that order.

In particular one deletion never suffices, since each edge can be followed by a deletion sharing its endpoint, whose result is still nonplanar. Thus an unordered *marked* pair, not merely the count of deleted edges, distinguishes 60 successful planar repairs from 45 failures. Separately the usual Petersen two-pentagon model contracts the five spokes to K5: the outer cycle and inner star supply the ten distinct edges. This is a minor relation, not a claim that contractions preserve lengths.

## Explicit integer drawings

Put A=(0,0), B=(39,0), C=(0,80) and H=(9,40). The outer triangle has edge lengths 39,80,89. H is strictly inside and its distances to A,B,C are 41,50,41. Therefore:

1. **Triangular prism:** nest two copies of the triangle at dilation factors 1 and 3 about H and join corresponding vertices by radial segments. Planarity follows from strict nesting and the three disjoint radial paths in the annulus. The radial lengths are 82,100,82. Any subdivision of those nine edges into a specified finite number of pieces can be drawn by equal rational subdivisions and one dilation. Thus all 60 successful Petersen repairs have explicit integer drawings. For the typical reduction, suppressed paths take at most three pieces each (there is precisely one edge between endpoints of the removed edges), so dilation by 6 is enough.
2. **K3,3 minus any edge:** its two degree-2 endpoints, when suppressed, give K4. The picture A,B,C,H is already an integral K4; bisect the two required edges and dilate by 2.
3. **K5 minus any edge:** insert J=(42/11,40) inside triangle A,C,H and join it to those three corners. Its lengths to A,C are 442/11 and to H is 57/11. A dilation by 11 makes everything integral. The missing edge is BJ.

The archived odd-cycle/Pythagorean analogy becomes an actual transfer here: the integer triangle at (39,80,89) pays every prism repair, while no Pythagorean lengths can repair either surviving K3,3 subdivision. This does not imply a bound on the number of Pollock summands.

## Exact finite check

For the 15 Petersen edges, all 105 unordered pairs were independently checked by enumerating every cyclic ordering of the incident arcs at each vertex. A face is an orbit of reverse-then-next; the planar condition is V−E+F=2. Counts by type were 30,15,60 as above. The named reductions give a proof without that enumeration.
