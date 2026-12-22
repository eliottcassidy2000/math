# Only nonprivate cliques need original-vertex SDR

2026-12-22. Sharpens the [functional-cycle vertex SDR theorem](https://github.com/eliottcassidy2000/math/blob/3b111d645f64fa59aeee4413b6639eddb59fdb0b/research/weil-erdos151-maximal-clique-vertex-sdr-functional-cycle-selector.md). In the older theorem matching all maximal cliques was convenient but unnecessary.

Call a maximal clique private if it contains a pair occurring in no other maximal clique. Every maximal size-two clique is private. Let N be the nonprivate maximal cliques, hence all have size >=3.

**Theorem.** If N has an SDR among original vertices, then #151 holds. More generally N may be partitioned into bundles each having common intersection of size >=3, and an SDR of these intersections suffices. Either condition allows unbounded total numbers of maximal cliques, degree, and pair ownership. The same deficit bound uses only missed nonprivate bundles.

Proof: apply the functional-cycle construction to matched N (or matched common intersections). Since each represented vertex has at least two allowed neighbors, in any nontrivial sink SCC a terminal longest path gives two cycles of distinct lengths. Choose one not length3 and route other vertices to these anchors. This provides a triangle-free marked graph hitting all matched demands; the property of original size-two maximal edges is no longer needed.

Now for each still-uncovered PRIVATE maximal clique C, mark one private pair. It belongs to exactly C. If it creates a triangle, some original maximal clique contains that triangle, necessarily C because it contains the private pair. But C had no previous mark at all. Contradiction. A later private mark at another clique cannot enter C. Thus every private maximal clique is hit while preserving triangle-freeness. This postpones ALL private cliques, not merely the edge cliques. When a missed nonprivate bundle is not already hit, one vertex in its common intersection hits every clique in that bundle; deleting such vertices gives the same H(n-d) bound where d counts unmatched bundles (or a smaller common hitting set if available).

## Finite classification
Independent enumeration of all 33,866 labeled graphs on orders 2..6, enumerating maximal cliques and their physical pair-owner counts, then matching ONLY nonprivate maximal cliques to original vertices:
- all 1,098 labeled graphs on orders 2..5 have full nonprivate matching;
- at order 6, 32,753 of the 32,768 graphs match fully; the remaining 15 have deficiency2.
These 15 are exactly the labeled octahedral graphs K(2,2,2): there are 6!/(2^3*3!)=15 distinct labelings, the eight maximal triangles have no private pair, so they cannot match to six vertices. Independently they have a triangle-free selector by marking edges between any two opposite pairs. Thus the theorem plus this exception proves #151 on all graphs of order <=6 (already a finite checkable range), but more importantly identifies the first failure of the incidence-matching criterion, which is literal Platonic geometry rather than an arbitrary matching shortage.

The census also shows that 860 deficient FULL vertex-matching graphs in the predecessor shrink to just 15 after postponing private pairs. The missing general branch is a genuine nonprivate Hall deficit after common-core bundle compression. That is a new reduction, not an unrestricted proof of #151.
