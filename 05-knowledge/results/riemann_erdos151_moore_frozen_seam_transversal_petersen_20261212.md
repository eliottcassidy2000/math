# The exact edit price of the frozen two-center #151 seam

This extends the [frozen odd-cycle seam](https://github.com/eliottcassidy2000/math/blob/f1ffe3c1e0d3f0e4868fd9ffce5e1d529d3f1875/research/erdos151-frozen-star-seam-two-sat-odd-cycle.md). All repairs here are in a restricted host and boundary model.

## Weighted repair is exactly odd-cycle transversal

Let G be triangle-free with at least one edge. Add two unpinned adjacent universal vertices v,w to G and pin the original vertices. Freeze their star edges blue, or add two private leaves per pinned vertex and freeze the pair of private spokes red to make each pinned star nonempty. Charge a positive price c_p if the frozen choices at pin p are altered, with no cost at the free centers. Seek the same red selector as in the frozen problem: no red triangle and every required maximal star and root triangle hit.

Then the exact price is the minimum weight of a set S with G−S bipartite. This equivalence even holds if each altered pin may add only one red pair while retaining all original reds. At the optimum use the canonical edit at p∈S: color the pair of spokes to v,w red at p. If counting individual added red pairs at pin-dependent cost, the price is also the same.

Necessity: let S be the altered pins in a feasible selector. Each p∉S must hit triangle vpw at v or w; select either chosen center if it has two. If p,q are adjacent untouched pins, the root triangles vpq and wpq force the pq pair of spokes red at both v and w. Thus p,q cannot select the same center, since their two optional pairs would close a red triangle in that star. The untouched graph is bipartite.

Sufficiency: freeze the one new pair at every p∈S. At each center, include the pair of spokes corresponding to every edge of G. For each p∉S, include the pair corresponding to triangle vpw at the center assigned by a proper two-coloring of G−S; do not add another pair for p∈S. The star red triangles would be either triangles in G or two same-center assignments on an edge, neither of which can occur. Each root triangle has exactly one red; the nontrivial free stars each hit because G has an edge. As usual, private red pairs handle pinned stars when they too must be hit. Different canonical selections for a fixed minimum S are counted by 2 to the number of connected components of G−S.

## Degree 2 to degree 3 at diameter 2

For any odd cycle the exact price is min_p c_p. At unit cost, C5 has 5 cheapest supports and 10 canonical selections; C27 has 27 supports and 54 selections. The cycle geometrically becomes a path after one removal. Degree two is not what makes the selector formula work, but it does make a single removal suffice.

For the cubic diameter-two Moore graph, represent Petersen as KG(5,2): ten unordered pairs of five labels; adjacency means disjointness. The exact unit edit price is **3**, with **30** cheapest supports and **80** canonical selections. The proof uses the geometry of pairs on five labels:

* Every edge, e.g. 01--23, lies in four pentagons. In a complementary length-four path between its endpoints, the first internal vertex next to 23 is 04 or 14, and the last internal vertex next to 01 is 24 or 34. Those intersect in 4, so their unique common neighbor is the remaining pair. There are 12 pentagons in all, six through each vertex, four through each adjacent pair, and two through each nonadjacent pair (the last by symmetry and double counting pairs in pentagons).
* Two deletions cannot cover all 12 pentagons. A triple inducing two edges has overlap count 4+4+2 and common intersection at most two, so covers at most 10. A triple inducing exactly one edge has overlap count 4+2+2: the third vertex meets both endpoint pairs, and it can occur only as the unique common neighbor in the complementary path. It occurs as that middle vertex for exactly one of the four paths. Thus such a triple covers at most 11. Consequently all successful triples must be independent.
* Three distinct pairwise intersecting pairs either share a label (20 triples) or form the three edges of a triangle on labels (10 triples). In the first case delete e.g. 01,02,03. Of the remaining vertices, six are the edges of the tetrahedron on 1,2,3,4, where disjointness is its three opposite-edge pairs; the remaining vertex 04 joins one endpoint of each pair. The result is a tree with two proper two-colorings. In the second case delete e.g. 01,02,12. The residue consists of isolated 34 plus the six vertices i3,i4 for i=0,1,2. Adjacency connects opposite sides for unequal i, drawing a hexagon with four colorings including the isolated vertex. The 80 total are 20·2+10·4.

The tetrahedral and hexagonal pictures prove the two feasible support types; they are not identifications of a planar tiling with the Petersen graph. The resulting distinction 1 versus 3 survives in the precise boundary edit metric, not necessarily in any unpinned #151 minimization.

Archive draws: the odd Moore cycle recovered from a carousel Gram matrix; tetrahedral opposite pairs from the six free chords on five labels; and the earlier odd-contact/matching obstruction (here it becomes an exact vertex-deletion cost, not merely a lower bound). An arithmetic next test is whether another restricted boundary family replaces bipartiteness by signed-cycle consistency without letting a single pin edit disturb more than one variable.
