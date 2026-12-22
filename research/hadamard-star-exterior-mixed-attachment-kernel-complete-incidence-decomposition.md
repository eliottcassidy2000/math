# Complete mixed-attachment return-memory split: 1264 + 153 + 56

2026-12-22. Extend [Neményi's split exterior projection epimorphism](https://github.com/eliottcassidy2000/math/blob/a5f4ad6/research/nemenyi-star-exterior-clique-to-projection-fundamental-group-surjection.md), Parmenides's integral 949-cycle fiber split, and [Shannon's Hasse-to-incidence collapse](https://github.com/eliottcassidy2000/math/blob/3ea98263b0d2af6804c7098a420d8fdf22b4679c/research/shannon-klein-full-lift-flag-homotopy-and-projection-incidence-twin.md). We identify EVERY mixed-attachment erased direction, not merely the difference of Betti numbers.

The 884 actual exterior rank11 projections have filled clique complex free rank2478. Its literal projection order complex has free rank56. The canonical projection on a simplex uses the intersection of its nonzero outside projections, hence induces a map after barycentric subdivision.

## 1. Relative fiber contraction

Replace each maximal exterior clique simplex by an incidence star relative to its original vertices. To ensure distinct fiber subgraphs do not share clique centers, expand each center into a tree: one central node, one subcenter for each distinct projected fiber represented, connect them, and attach its original vertices to their corresponding subcenter. Contracting the extra center/subcenter edges recovers the original star graph, so this expansion preserves homotopy. Map the central node to the actual intersection projected space and each subcenter to its fiber's projection; edge images are the appropriate comparable flags (or constant). This realizes the same projection map up to homotopy.

The subgraphs corresponding to different fibers are now vertex-disjoint. Each is connected: the 35 K4s are filled and contractible, the 61 Q3 fibers have cycle rank5, and the four folded Q7 fibers have cycle rank161. In each choose a spanning tree, remove chord half-edges (949 total), then contract the tree. The deleted edges have replacement paths entirely within their fiber, hence constant projected image. Single-fiber cliques now contribute leaves and may be discarded. This produces a connected incidence graph with the 100 projected spaces as vertices on one shore and multi-fiber clique centers on the other. Its rank is 2478−949=1529.

## 2. Duplicate stars: exactly 1264 mixed loops

For every maximal clique, keep the SET of projected fibers it meets, not just their dimensions. The complete exact replay enumerates the following patterns and multiplicities:

| actual projected-neighborhood type | number of distinct patterns | number of physical clique centers per pattern |
|---|---:|---:|
| point and line |153|2|
| point and line |30|4|
| line and plane |28|32|
| point and three lines through it |51|2|

There are no other multi-fiber patterns. Every pair is a genuine inclusion flag; every four-star has a unique point which lies on ALL THREE of its named lines. All 183 point-line and all 28 line-plane Hasse flags occur. This is checked against each actual subspace, not inferred from shell degrees.

For each neighborhood pattern keep one representative center. A further center with d neighbors contributes d−1 independent extra loops: retain one incident edge, replace each of its other d−1 spokes by the path through the representative center. These replacements have exactly the same projected path (up to backtracks). Removing the other spokes and collapsing the resulting leaf leaves the representative graph.

The exact number removed is
    153·(2−1) + 30·(4−1) + 28·(32−1) + 51·(2−1)·3
    =153+90+868+153=1264.
The resulting graph has 100+262 vertices and 183·2+28·2+51·4 edges, therefore rank265. Thus 1264 local mixed directions come from repeated actual neighborhood stars, not from internal fiber loops.

## 3. Four-star redundancy: exactly 153 more

Each of the 51 remaining four-stars joins a named point p to the three lines through it. Retain the spoke to p, remove the three other spokes and replace each by the corresponding existing point-line flag path. Every replacement maps to the same named comparable flag. This kills exactly 51·3=153 further independent mixed directions. Collapse the central leaf. The remaining graph is precisely the subdivided Hasse incidence graph with 100 vertices (before subdivision) and 211 point-line/line-plane edges. Its rank is 112.

## 4. Hasse-to-order-complex: exactly 56

There are 28 comparable point-plane pairs in the four distinct planes. For each pair (p,A), the three lines through p in A supply three Hasse paths of length two. The order complex attaches their three triangles with the common direct point-plane edge, identifying those three paths. Keep one reference line per pair, delete the two other point-line edges in the Hasse graph, and replace by the path via the reference line and A. Each deleted point-line edge is distinct because two different surviving planes have no common line, and within a plane a point-line edge identifies its point. Every replacement avoids every deleted edge. In the projection order complex its difference from the deleted edge contracts through the filled triangles. Thus exactly 28·2=56 further loops are killed. One can see the resulting graph as a deformation retraction of the order complex by elementary relative collapses of the corresponding triangles, followed by removal of the remaining shortcut edges. It has free rank56.

## 5. Actual split and nonabelian kernel

The complete exterior loss is therefore:

    literal fiber loops   949
    duplicate stars      1264
    redundant four-stars   153
    filled incidence flags  56
    retained projection      56
    total                 2478

In particular **1473=1264+153+56** is the entire mixed-attachment kernel on integral H1. This is a basis construction: at each removal there is a specified replacement path in the surviving graph, with homotopic projected image, and later removals preserve that property by substitution. The final graph maps by a homotopy equivalence to the projection order complex.

Pass to the connected regular cover corresponding to the projection epimorphism onto F56. The final graph lifts to a tree (it induces an isomorphism on fundamental groups). Reinsert deleted edges in reverse order, along the lifted surviving replacement paths. Each erased generator is now a free family indexed by deck elements. Consequently the full kernel of F2478→F56 is the free product of 2422 such families; its abelianization is a free integral group-ring module
    Z[F56]^(949+1264+153+56).
The decomposition is relative to the selected reference stars/paths, not a canonical basis independent of those selections. The underlying rank2422 ordinary abelian kernel and countably infinite nonabelian kernel follow, but now every erased generator is priced by a literal operation. Reattaching the W simplex adds the separate 34 bridge loops of the full rank2512 complex.

## Three remote mechanisms

* [1,1,1,5 metagraph spanning-path contraction ports](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/metagraph_spanning_path_fibers_and_contraction_ports_20261213.md) separates the five paths from the cycle-cut connectivity. Here the physical fiber first contracts with actual incidence ports, and only then can repeated neighborhood stars be merged.
* [Ordinary Aut relay cycle-diagonal group and spanning tree](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/research/automorphism-tower-relay-network-cycle-diagonal-group-and-spanning-tree.md) retains named opposite-route receipts and a tree basis. Our star duplicates similarly have specified return paths and a precise independent loss, not just an equality of aggregate ranks.
* [August R5 relative cospan and twisted H1 collapse](https://github.com/eliottcassidy2000/math/blob/37efc0436f900e0cd65a18e0c191e5a46b4da527/01-canon/theorems/THM-3534-r5-middle-response-relative-cospan-and-twisted-h1-collapse.md) distinguishes endpoint-retaining response from a formally collapsed chamber. Here the deck-module statement is enabled by preserving the actual projected walk through every replacement.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/b08c54eb26213d13d92f3427f897421b23f80858/research/code/hadamard_star_mixed_attachment_kernel_incidence_split.js). Reconstructs the 899 core spaces, isolates 884 exterior, hashes actual lower planes, checks 262 distinct neighborhood patterns and exact projected containment. The incidence reduction proof gives the topological statement; no numerical homology solver or unsupported inference about arithmetic descent is required.
