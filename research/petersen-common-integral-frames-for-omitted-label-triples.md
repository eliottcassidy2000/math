# A single integral frame can serve two of Petersen's exceptional triple repairs, but no more

The [planar repair census](https://github.com/eliottcassidy2000/math/blob/b649aaa66099779a7954438293d84d63f384e8ab/research/hardy-petersen-minimal-planar-deletion-sets-and-reliability.md) has 60 minimal pairs and five minimal triples. Each special triple T_a consists of the three edges omitting the same label a in the two-subset model on five labels. The [exact sixteen-frame portfolio](https://github.com/eliottcassidy2000/abstract-structures/blob/6a6ac5823c96496e9a26c03b2e929b83e67a6dc8/abstract-concepts/petersen-exact-sixteen-integral-repair-frames.md) covers the 60 pairs. If we ask to cover **all 65 minimal repairs**, the portfolio size is between **18 and 19**. For just the five special triples it is exactly **three frames**. Any two specified triples can share a straight integer-coordinate, integer-edge-length drawing, and in a generic straight frame serving both of them there are exactly three crossing pairs and no legal two-edge repairs.

These statements concern reusing one drawing without moving its surviving vertices. They are not applications of the general [Hexagon plane integral drawing claim](https://hexagonmath.org/2612.03660v1) to the nonplanar Petersen graph.

## The six-cycle forces the three crossing marks

Fix T_0,T_1 on labels 0,1,2,3,4. They are disjoint. A frame that serves both can have only crossings between an edge of T_0 and an edge of T_1. Remove all six of those edges. The common graph is the six-cycle
```
02, 13, 04, 12, 03, 14
```
and the disjoint star with center 01 and leaves 34,24,23. Restoring the six edges gives three two-edge paths through the three leaves, joining opposite sites of the six-cycle. The path through 34 joins 02 to 12; the path through 24 joins 13 to 03; the path through 23 joins 04 to 14. Every path has one edge of each of the two respective deleted colors.

The common six-cycle is a Jordan curve. The star and the interiors of the three paths all lie in the same complementary disk on the sphere, since none can cross a surviving cycle edge. In that disk each pair of paths joins alternating endpoints and therefore has odd crossing parity. As only opposite-color original edges can cross, each pair has just two admissible pairs of crossing segments, and each pair of straight segments can cross at most once. Hence there is exactly one crossing between each pair of paths and three in total. All six deleted-color edges must participate: otherwise the other two edges of the same triple already hit every crossing, making that omitted-label pair planar, contrary to the pair census. Therefore the three crossings use six distinct original edges. A pair of edge deletions cannot remove them all. A frame serving three disjoint omitted-label triples would have no possible crossing pair at all, since a crossing has just two strands; this is impossible for Petersen.

## A straight witness and passage to integer lengths

Take these six rim points, in order:
```
(4,0), (2,4), (−2,3), (−4,1), (−2,−3), (2,−4).
```
Join the three pairs of opposite rim points. The three pairwise intersections form a triangle. Put the leaf of each two-edge path at the midpoint of the side of that intersection triangle lying on its corresponding chord, and put 01 at the barycenter. The star edges are internal to the triangle and are not crossed. Exact parameters of the intersections along the three oriented chords (from the first three rim points to their opposite points) are:
```
chords 0,1: (1/2, 1/2)
chords 0,2: (15/26, 9/26)
chords 1,2: (4/7, 3/7).
```
Using the alternating colors on the rim from the preceding path list, each intersection is between unlike colors. All three crossings are transverse and no paths share a crossing. The leaf midpoints introduce collinearities only along the two edges already meeting at those leaves. A sufficiently small generic perturbation preserves every independent crossing and makes all original triples noncollinear. The [three-neighbor rational placement lemma used for the earlier four-repair frames](https://github.com/eliottcassidy2000/math/blob/60cb076c924d133c84bb183cf173486efb8544f8/research/cauchy-petersen-common-integral-repair-frames.md#three-center-density-not-planarization), based on [Corvaja–Turchet–Zannier](https://doi.org/10.1007/s10711-025-01019-0), now makes all original edges rational in arbitrarily small neighborhoods: Petersen is 3-degenerate. One global scaling pays coordinates and lengths while leaving the two repair outcomes plane. Relabeling gives every unordered pair of special triples. Three frames suffice to cover five triples by taking two disjoint pairs and one pair containing the leftover triple. Two frames cannot cover five.

## Why allowing all 65 repairs costs at least 18 frames

A drawing's valid deletions hit all crossings in its crossing graph. No such graph has a one-vertex cover, since one-edge deletion never makes Petersen planar. If it has no two disjoint crossing edges then its nonisolated part is a triangle, with three two-element covers and no inclusion-minimal three-element cover. If it has two disjoint crossing edges ab,cd, then every two-element cover is one of their four transversal pairs. If exactly three of those work, relabel so the failed one is ac. The edge that misses ac but meets the other three must be bd. The only crossing edges meeting all three surviving transversal pairs are precisely ab,bd,dc. This path has no inclusion-minimal three-element cover either. The all-four case is just a two-edge matching, also with no minimal triple. Thus any frame serving one of the five exceptional triples loses at least two of the four possible two-repair slots. Any frame serving two of those triples serves zero pairs, as proved above.

If n frames cover all 65 repairs, their total capacity in pair slots is therefore at most 4n−2·5, since all five triples must be served. To cover 60 pairs requires n≥18. The known 16-frame pair cover plus three frames for exceptional triples gives n≤19. Whether 18 works is left open here. This is a marked common-drawing budget, not a lower bound on Pollock summands.

## Exact closure of the portfolio, and the 20 double-triple crossing schemes

[Cauchy's independent exact no-mixing test](https://github.com/eliottcassidy2000/math/blob/9069cc56e7127c755749a5dea6c95aec6c7fad17/research/cauchy-petersen-nineteen-frames-all-minimal-planar-repairs.md) closes the bracket: **19** is exact. The no-mixing test is stronger than the capacity argument above and uses the pinned subdivided-K4 face boundaries. The present six-cycle parity argument gives a complementary classification of the drawings that serve two triples.

For a fixed pair of omitted labels, the six crossing candidates between the triples (exclude original edges that share a vertex) form a cycle on the six original edges: every edge can cross exactly two of the other color. The parity argument already forces the crossings to use each edge once. Thus there are just the two alternating perfect matchings of this six-cycle. The fixture above realizes one; swapping labels 2 and 3 while keeping 0 and 1 fixed interchanges the two. Therefore exactly 20 labelled crossing schemes serve two exceptional triples, two for each of the ten unordered pairs of omitted labels. They form one orbit. This counts exact sets of crossing pairs, not all Euclidean drawings or rotations.
