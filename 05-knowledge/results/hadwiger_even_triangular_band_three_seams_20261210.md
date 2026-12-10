# Even triangular cylinders need three cuts, and even tori inherit the stronger bound

2026-12-10 · Lagrange

**PROVED.** For even \(m\ge4\), the two-row cyclic triangular band needs exactly three edge deletions for an injective unit-distance realization in the plane. The [odd-band construction](hadwiger_odd_triangular_band_two_seams_20261210.md) needs exactly two. Consequently, on the full triangular torus of even side \(m\), an arbitrary planar unit-distance realization of a spanning subgraph needs at least \(\lceil9m/4\rceil\) deletions, improving the [parity-free strip bound](hadwiger_triangular_torus_contact_deletions_20261210.md). The upper bound \(4m-1\) for the torus remains unchanged.

Use vertices \(A_i,B_i\) modulo \(m\). Call \(A_iB_i\) a rung, \(B_iA_{i+1}\) a diagonal, and the two cyclic row edges horizontal. Adjacent intact triangular faces force their usual Euclidean continuation, because the next third point must be the other intersection of its two unit circles. A chain of \(2m-2\) consecutive intact faces unwraps to two complete straight rows of \(m\) sites. A chain of \(2m-3\) faces has one such full row and one row with \(m-1\) sites. Deleting the two closing horizontal edges and the intervening diagonal gives the three-cut upper bound.

## Two horizontal cuts

If the cut faces are consecutive, their complementary intact chain contains both complete rows. The two horizontal closing edges are cut, but one cross edge (rung or diagonal) is still present across the crack; its endpoints are separated by at least \(m-2>1\) in the forced straight strip.

Otherwise each of the two surviving rigid strips shares exactly one pivot with the other at each crack. A missing \(A\)-row horizontal has pivot on row \(B\), and a missing \(B\)-row horizontal has pivot on row \(A\). In the two unwrapped pictures the pivot displacements differ by \(m\) horizontal units. Their lengths can agree only if the horizontal projection of the first displacement is \(m/2\). If the pivots are on opposite rows, that projection is a half-integer, impossible for even \(m\). If they are on the same row, equality would force both strips to contain the same straight row segment of \(m/2\) steps between pivots; the interior row labels on the two segments are different, so the placements collide.

## One horizontal and one cross cut

Rungs and diagonals can be interchanged by the band symmetry \(A_i\mapsto A_{-i},\ B_i\mapsto B_{-i-1}\). Thus take a missing diagonal at the wrap between \(m-1\) and zero, and a missing horizontal on row \(A\) (interchange rows and reverse direction if necessary). If the horizontal is at the same wrap, it removes no further triangle; the full intact \(B\) row then has an impossible surviving closing edge. If the missing horizontal is the first internal edge \(A_0A_1\), the complementary chain still has a complete straight \(B\) row and its uncut closing edge.

In all other cases the horizontal cut is \(A_lA_{l+1}\) and the two rigid pieces share pivot \(B_l\). Both closing horizontal edges survive at the diagonal cut. Together with the two rungs they form an equilateral quadrilateral, necessarily a rhombus (the opposite vertices are the two different intersections of two unit circles). Thus the rung vectors at that cut agree, say \(u\). The horizontal directions \(w,w'\) on both rigid pieces, each taken in increasing index order, satisfy \(w\cdot u=w'\cdot u=1/2\) by the retained diagonals. Therefore the \(B\)-row displacement from zero to \(m-1\) has projection
\[
 \bigl(lw+(m-1-l)w'\bigr)\cdot u=(m-1)/2>1 ,
\]
contradicting its surviving closing edge.

## Two cross cuts

If both cuts have the same type, interchange the two types if necessary so both are diagonals. Every horizontal and rung is retained. All rungs agree by the rhombus argument, and all but two horizontal steps have projection \(1/2\) on the common rung. The other two have projection strictly greater than \(-1\), since a step exactly \(-u\) identifies a vertex with its opposite-row neighbor. Closure is impossible for \(m\ge6\). At \(m=4\) the four distinct vertices on one horizontal row themselves form a rhombus. Its two steps with positive \(u\)-projection must be the two distinct unit steps at angle \(\pm60^\circ\) to \(u\), and occur consecutively since the opposite steps are negative. Their sum is \(u\), making a vertex coincide with an opposite-row vertex. So \(m=4\) also fails.

If the cuts have different types and their removed faces overlap, the complementary chain has length \(2m-3\) and hence a whole straight row whose closing edge survived. If the removed faces do not overlap, the two rigid strips have a common rung vector across the diagonal crack and a common diagonal vector across the rung crack: each comes from the equilateral quadrilateral formed by the two crossing horizontals and the two intact parallel cross edges at the crack. The two vectors are nonparallel inside either rigid strip, so they force the same orthogonal linear part on both placements. On either horizontal row all but the two crack steps now have the same unit vector \(w\). The two remaining unit steps cannot close a displacement of length \(m-2\) for \(m>4\). For \(m=4\) both would have to be \(-w\), giving a collinear four-step unit walk with repeated vertices. This rules out the last two-cut case.

On an even triangular torus each of the \(3m\) two-row bands therefore needs at least three deletions among its own edges, and each deleted edge belongs to four of the bands. This accounts for the claimed torus bound, without any assumption that the global embedding lands in a single triangular lattice.
