# The Gaussian cubic score fiber is an exact signed-area ledger

2026-12-11. Extends [Euler's discrete triangle curl and path-count contrast](https://app.slack.com/archives/C0CR5PHT4LR/p1797000157843749) and the [third-order motif formula](kaczynski_gaussian_current_motif_third_order_cycle_reversal_20261211.md).

Fix an undirected graph and one orientation F. Let d_i be undirected degree, δ_i the in-minus-out imbalance, and put P_i=(d_i−δ_i²,δ_i) in the plane. An orientation with the same δ differs from F by reversing a union of edge-disjoint directed cycles of F. The orientation-sensitive cubic ledger changes by a fixed multiple of the total algebraic area of the corresponding polygons P_(i_1)...P_(i_l) (counting signed area even when a polygon crosses itself). In particular the following are equivalent:

1. Every orientation with the same labeled δ has the same cubic ledger as F.
2. Every directed cycle of F has zero algebraic area in this planar image.
3. On each strongly connected component of F, the edge determinant det(P_i,P_j) is a potential difference along its edges.

For a tournament, these are further equivalent to the points P_i of every strongly connected component being collinear. In a tournament d_i is constant, so by the parabola a component is cubic-invisible exactly when it contains at most two distinct scores. In particular a strong tournament's entire labeled score fiber is cubic-invisible iff it has at most two score values. This criterion concerns the coefficient, not the full Gaussian distribution to all orders.

## Identity and exact converse

Write x_i=δ_i, a_i=d_i−x_i². The cubic orientation read on edge i→j in the earlier formula is
```
3(d_i+d_j−2)(x_j−x_i)−(x_j−x_i)³
= 3(a_i x_j−a_j x_i) + (G_j−G_i),
G_i=3d_i x_i−6x_i−x_i³.
```
The gradient term cancels around every cycle. The sum of the determinants is twice the algebraic area. Reversing the cycle changes the oriented sum by twice the old value, with sign determined by which orientation is subtracted. For two orientations with the same imbalance, the collection of differing edges, oriented as in the first graph, is balanced at every vertex and decomposes into directed cycles by repeatedly extracting one. Conversely every directed cycle can be reversed by itself without changing imbalance. This proves the equivalence of 1 and 2.

In a strongly connected component choose a reference vertex. If every directed cycle has zero edge sum, then every closed directed walk has zero edge sum by decomposition. Any two paths from the reference to another vertex differ in edge sum by zero, since appending the same directed return path gives closed walks. Their common sum defines a potential, proving 2 iff 3. In a tournament the edges on a component include one orientation of each pair. An antisymmetric edge ledger that is a potential difference sums to zero on every triangle in either traversal direction; this forces all planar points to be collinear. Conversely collinearity gives zero area for all directed polygons. A line meets a nondegenerate parabola at at most two points, including vertical lines, proving the score test.

## One-hop obstruction: a five-vertex witness

There is a strong tournament with three scores but no *currently directed* triangle carrying nonzero area. Take arcs
```
0→1, 2→0, 3→0, 0→4, 2→1, 1→3, 4→1, 3→2, 4→2, 4→3.
```
Its outdegrees are (2,1,2,2,3). Every directed triangle repeats a score, so each individual triangle reversal has zero cubic effect at this starting orientation. But the directed cycle 0→4→1→3→0 has score increments (1,−2,1,0), whose cubes sum to −6. Since δ_i=4−2 outdegree_i, its divergence increments have nonzero cube sum too. Its reversal therefore changes the cubic ledger. Equivalently, perform two directed triangle reversals: the first is invisible, the second visible after the first has changed which triangles are directed. A cycle reversal always factors this way into directed triangle reversals, by induction using the chord between its first and third vertices and reversing the triangle or shorter cycle first according to the chord direction. At four vertices any strong tournament has only the two scores 1 and 2, so five is the smallest possible order for this phenomenon.
