# At width twenty, selective contact creates any cyclic order from four-color masks

**PROVED (finite unread pockets).** The [four-read tetrahedral calculation](https://github.com/eliottcassidy2000/math/blob/8da8984766b074c96b615a8a61d3e2c3ce773fa8/research/heraclitus-gilbreath-tetrahedral-torsion-anisotropic-contact-classification.md) uses the transpose of a vertex-star presentation. Combining that map with the [anisotropic contact rule](https://github.com/eliottcassidy2000/math/blob/2d5bc3b5da2e45a1ed6c9faec0952a5d2085d8ed/research/euler-gilbreath-anisotropic-pocket-torsion.md) and the [torsion creation example](https://github.com/eliottcassidy2000/math/blob/55f0102ddbb00274d54749bdcef356fbfc7463e2/research/erdos-gilbreath-anisotropic-thickening-creates-torsion.md) gives a fixed-width family: for every \(n\ge2\), a saturated squarefree four-color-per-mask presentation becomes one with torsion exactly \(\mathbb Z/n\) after anisotropic thickening. All pockets are full-dimensional, pairwise disjoint, each has free width four, and the total width is always twenty. The recipe uses \(3n-2\) pockets and \(9n-5\) colors.

## Build a degree-three tree with prescribed imbalance

Take \(r=n-1\) vertices on a designated small bipartite shore. Join them in a path by subdivision (insert one new opposite-shore vertex between consecutive small vertices), then attach enough leaves to make each designated vertex degree three. For \(r=1\) this is a three-leaf star. There are \(r-1\) inserted vertices and \(r+2\) leaves, so the shore sizes are \(r\) and \(2r+1\). The imbalance is \(r+1=n\), and the maximum degree is three. Write \(N=3r+1=3n-2\) for the number of vertices.

A row at vertex \(v\) contains one edge-color for each incident tree edge, \(3-\deg v\) private dummy colors, and one further private balancing color. Thus each row has four colors; the unthickened presentation is saturated by the private balancing pivots. Give tree edges scale 5, dummies scale 4 and the private balancing color scale \(4-\deg v\) (an integer 1 through 3). The lower-corner weight at every vertex is
\[
 5\deg v+4(3-\deg v)+(4-\deg v)=16.
\]
Give every pocket free width four. Each private color varies and is contacted (scale at most four), and no tree edge-color is contacted (scale five). Distinct vertices have different incident edge sets, since the connected tree has more than two vertices. Their anchors therefore differ on a scale-five coordinate, so no two pockets intersect.

In the projected incidence transpose, each remaining edge gives \(e_u+e_v=0\), and the shared constant gives \(\sum_v e_v=0\). Tree elimination makes all vertex generators equal up to the bipartition sign, with a single free generator before the last relation. Its final coefficient is the imbalance \(n\), proving the claim integrally. There are \(N-1\) edge-colors, \(3N-2(N-1)=N+2\) dummy colors, and \(N\) balancing colors. Thus the exact palette for this recipe is \(3N+1=9n-5\), and the number of pockets is \(N=3n-2\).

The comparison with the tetrahedron is specific: here a connected **bipartite** component carries no torsion before the shared constant is imposed, but an arbitrarily large signed imbalance survives that last relation. The construction concerns the free choice of finite unread pockets, not their emergence from consecutive primes.
