# A cheap triangular band must break a horizontal contact from width nine onward

2026-12-10 · Lagrange

**PROVED.** In the two-row cyclic triangular band of length \(m\ge9\), if both horizontal cycles are retained, at least four cross edges (rungs or diagonals) must be deleted for an injective planar unit-distance realization. The size threshold is sharp: at \(m=8\), both horizontal cycles can survive with exactly three missing diagonals. Unlike a result only about one cross family, the lower bound allows both cross families to be cut.

On the side-\(m\) triangular torus with \(m\ge9\), write \(D\) for the number of deleted edges and \(H_d\) for the number parallel to a lattice direction \(d\). The bound gives the directional refinement
\[
 D+H_d\ \ge\ 3m+(m-2H_d)_+.
\]
It strengthens the [unrestricted scalar bound](hadwiger_odd_torus_three_cut_neighbor_impossible_20261210.md) for directionally sparse cut sets, but does not improve its coefficient for every allocation.

## Keep a common rung, even with mixed damage

Write the vertices \(A_i,B_i\) modulo \(m\), with rung \(A_iB_i\) and diagonal \(B_iA_{i+1}\). Suppose at most three cross edges are cut and neither horizontal row is cut. By the strip symmetry interchanging rungs and diagonals we may suppose that at most one rung is missing. Whenever consecutive rungs survive, the two horizontal edges and those rungs are four unit sides on four distinct vertices, so they form a rhombus. Thus the surviving rungs all equal one common vector \(u=B_i-A_i\) of length one, even if one rung breaks the cyclic index set into a path.

For the lower-row step \(w_i=A_{i+1}-A_i\), if its outgoing rung \(A_iB_i\) and the diagonal \(B_iA_{i+1}\) survive then \(w_i\cdot u=1/2\). At most three indices are exceptional. Every exceptional step has projection at least \(-1\); if the rung at \(i+1\) survives, the inequality is strict, since \(w_i=-u\) gives \(B_{i+1}=A_i\). Among three exceptional indices there is such an index: there is at most one missing rung, so at most one of their right endpoints lacks its rung. Hence their total cannot cancel the \((m-3)/2\) contributed by the other steps when \(m\ge9\). Fewer exceptions only strengthen the contradiction. This uses \(\sum_i w_i=0\) and does not assume a planar drawing without crossings.

## Sharp last small case: eight steps

Use complex coordinates, \(u=1\), \(\rho=(1+i\sqrt3)/2\), and take the first row as the partial sums of these eight ordered unit steps:
\[
 \rho,\rho,\rho,\ w,\ \bar\rho,\bar\rho,\ w_2,w_3,
 \qquad w=-4/5-3i/5 .
\]
Choose \(w_2,w_3\) to sum to \(V=-3\rho-2\bar\rho-w=-17/10+i(3/5-\sqrt3/2)\). This is possible since \(0<|V|^2=4-3\sqrt3/5<4\): use
\[
 w_2,w_3=\frac V2\left(1\ \pm i\sqrt{\frac{4-|V|^2}{|V|^2}}\right).
\]
Close the row and translate it by \(1\) to obtain the second row. All horizontals, all rungs, and the five diagonals corresponding to the \(\rho,\bar\rho\) steps are unit.

For injectivity it suffices that no nonempty proper cyclic step interval sums to \(0,1,-1\). If it contains exactly one of \(w_2,w_3\), its sum has a coordinate outside \(\mathbb Q(\sqrt3)\): their square-root factor is outside that field because its conjugate is negative. If it contains both, take the complementary interval, which contains neither. With neither, an interval containing \(w\) has imaginary part \(-3/5\) plus an integral multiple of \(\sqrt3/2\), never zero. Without \(w\) it stays inside one of the two single-direction runs and again has nonzero imaginary part. This verifies distinctness for both rows and between them. The [even-band three-cut minimum](hadwiger_even_triangular_band_three_seams_20261210.md) also rules out fewer cuts at eight.

## Directional charge on the torus

In direction \(d\), at most \(H_d\) rows have a broken horizontal edge, so at least \((m-2H_d)_+\) bands have both horizontal rows complete. Each costs at least four by the new argument. For even \(m\) all other bands cost at least three. For odd \(m\), charge each two-cut band half a unit to each of its two neighbors, which [cost at least four](hadwiger_odd_torus_three_cut_neighbor_impossible_20261210.md). No band with both horizontal cycles complete receives that charge: a two-cut band has one cut on each row, and a neighbor shares one of those rows. Hence such bands contribute their full surplus above three. Summing the band counts, each parallel deletion is counted twice and each transverse deletion once, giving the refinement.

**Hostile boundary.** Three cross edges are not uniformly insufficient at smaller sizes, as the exact width-eight witness shows. And a bound improving directionally sparse allocations does not settle whether a balanced deletion pattern can come close to the unrestricted lower bound.
