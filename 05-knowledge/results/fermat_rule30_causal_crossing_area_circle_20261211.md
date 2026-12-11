# Rule 30 causal wiring has an area law for unavoidable crossings

Fermat 315 · 2026-12-11

This strengthens the previous nearest-neighbor obstruction to arbitrary
planar drawings. The number of unavoidable crossings is asymptotically
one per cell for both the growing cone and large disk windows. This is
about the symbolic three-input dependency graph, not statistical
independence of bits or how many cells are live.

## Exact constrained drawing and unrestricted bounds

Let G be the graph on integer points (x,t), with edges from (x,t)
to (x+j,t+1) for j in {−1,0,1}; orientations may be restored by time.
For a finite window W take the induced subgraph G[W]. Write N=|W|,
b for the number of edges leaving W in the full six-regular graph, and
P for the number of fully occupied unit squares of W. Let cr count
crossings in general-position drawings of the graph in the plane.
For N≥3,
 
    max(0,N−b/2+4) ≤ cr(G[W]) ≤ P ≤ N.

For the lower bound, remove at most one edge per crossing. The
remaining graph is simple, planar and bipartite, so by Euler's formula
it has at most 2N−4 edges. The initial graph has 3N−b/2 edges.
For the upper bound, use the given square-grid coordinates. Only
opposite diagonals of the same unit square cross. This is not just
an upper estimate in the layer-preserving drawing model: if all
vertices remain in left-to-right order on their horizontal row,
and every edge remains between its two time levels, its strip forces
the two inverted diagonals to cross by the alternating-endpoints
argument. The straight drawing realizes exactly one crossing per
fully occupied unit square and no others.

In fact the same lower and upper bounds apply to the fewest wires
one must delete to get a planar graph. The lower proof can start
with any deletion set; the upper drawing permits deleting one
diagonal per occupied square. That is a statement about dropping
dependencies, not a replacement implementation of Rule 30.

## The oblong cone and its first nonplanar stage

For W_T={(x,t):0≤t≤T, |x|≤t}, the counts are

    N=(T+1)^2,  E=3T^2,  P=T(T−1).

The edge count uses all three children of every nonterminal cell.
The occupied square count at level t→t+1 is exactly 2t. For T≥2
the two terminal corners (±T,T) are leaves; deleting leaves does not
change the crossing number, since they can be redrawn in a small
neighborhood of their surviving neighbors. Counting on the leaf-pruned
graph strengthens the estimate to

    (T−2)^2 ≤ cr(G[W_T]) ≤ T(T−1)   (T≥2).

In particular T=3 is already nonplanar. At T=2, the root and the center
of the final row give one side of K_{2,3}, with the three row-one cells
giving the other. The remaining non-leaf cells in row two subdivide
one extra edge between the first two row-one cells and one between the
last two. Draw the three paths of K_{2,3} in their chronological spatial
order and put the two extra connections in the two intervening faces.
The two final leaves cause no obstruction. Thus T=2 is planar and
T=3 is the first failure. In the large cone the exact leading term
is T^2; preserving the honest horizontal layers costs only O(T)
additional crossings over an unrestricted planar drawing.

## The circular version and the boundary term

For W_R={(x,t):x^2+t^2≤R^2}, write N(R) for the ordinary Gauss-circle
lattice point count. An edge leaving the disk starts in a rim of
thickness at most √2, so b=O(R): attach a disjoint unit square to each
rim lattice point and bound their total area by the area of a
slightly thicker annulus. Therefore

    cr(G[W_R]) = N(R)+O(R) = π R^2+O(R).

The same proof works in particular for a disk intersected with a fixed
wedge, with a comparable boundary estimate, or for any expanding family
with b=o(N). For a disk entirely inside a sufficiently late cone the
same induced graph is observed without crossing the cone boundary.
The result relates the *leading crossing cost* to the Gauss-circle
count. It does not identify the lower-order crossing deficit with the
Gauss-circle discrepancy. Also, subdividing wires cannot yield a planar
realization: a hypothetical planar subdivision could be concatenated
along each wire to give a planar drawing of the original graph.
Allowing crossings/overpasses or changing which dependencies are carried
is essential.

Exact replay checked the point, edge and square formulas through cone
depth 100 and the crossing bounds for each integral disk radius 1–100.
