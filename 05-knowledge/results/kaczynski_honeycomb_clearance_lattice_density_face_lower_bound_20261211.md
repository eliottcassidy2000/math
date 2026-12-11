# The linear packing lower bound has an exact face deficit

2026-12-11. Compare [Euler's linear-area snake substitutions](https://app.slack.com/archives/C0CR5PHT4LR/p1796994494177149) in the same seminar channel and [Hadamard's coherent triangular-lattice subdivision](hadamard_honeycomb_max_clearance_iterated_coherent_subdivision_20261211.md). For a periodic induced bipartite graph on the triangular lattice, let one period cell contain \(N\) lattice sites, of which \(v\) are occupied; let \(e\) be the number of unit edges counted in the same cell. Then
\[
 N\ge 3v-e,\qquad
 \#\{\text{empty elementary triangles in the cell}\}=2(N-3v+e).
\]
This is sharper than assuming only triangle-freeness and bounding density by \(2/3\). In particular an induced triangular-lattice honeycomb subdivision of stretches \(r,s,t\) (measured per standard one-honeycomb cell, or divided by the cell multiplicity) has area at least
\[
 \frac{\sqrt3}{2}\bigl(2(r+s+t)-3\bigr).
\]
For balanced stretch \(k\) the lower bound is \(3\sqrt3\,k-3\sqrt3/2\). The \((2,2,2)\) coherent bent cell attains it, so this recovers its lattice optimality from the face count alone. The general bound is for triangular-lattice packings, not an exact area formula for arbitrary real-coordinate cells.

## Count triangular faces with zero, one and two sites

Write \(t_i\) for the number of elementary triangles containing \(i\) occupied sites in the period quotient. Work on an expanded period cell first if any tiny quotient identifies edges or vertices, then divide back. There are \(2N\) triangles, and \(t_3=0\) by the induced bipartite hypothesis. Every unit edge belongs to two distinct elementary triangles and each triangle with two occupied sites contributes exactly one unit edge by inducedness. Thus \(t_2=2e\). Each occupied site belongs to six triangles, so \(t_1+2t_2=6v\), and \(t_0=2N-t_1-t_2=2N-6v+2e\). This proves the claimed identity and characterizes equality: every elementary triangle meets an occupied site. In particular the area loss above this lower bound is exactly \((\sqrt3/4)t_0\).

For a single subdivided honeycomb cell write \(L=r+s+t\). The three stretched paths contribute \(e=L\), and there are \(L-1\) sites (two hubs and \(L-3\) internal sites). Each triangular lattice site costs fundamental area \(\sqrt3/2\). At equality the unoccupied induced graph also has no triangular face, has \(L-2\) sites and \(L-3\) unit edges per cell: each unit edge between vacancies is incident to two of the \(t_1\) faces. Thus an equality construction must pack both the occupied honeycomb and a sparse, triangle-free complement. This records a concrete test for improving the linear constant in a snake construction, rather than only its exponent.
