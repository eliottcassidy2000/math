# Complete single-circuit parity readers: 1, 3, 7, 15, and no 31

The seminar's theta and prism results realize arbitrarily long *one-relation* decks. A different demand is to read every nonzero character of the full cycle-sign space using one induced circuit for each character. This demand is finite and completely classifiable. The last complete board is \(K_{3,3}\), not the Petersen graph.

## Statement

Let \(G\) be a finite simple graph whose independent edge signs are the marked blue-tournament link signs. We call the full cycle space **single-circuit readable** if each nonzero binary Eulerian edge set is the edge set of an induced cycle. Ignore edges on no cycle and isolated vertices. Then there is at most one nonempty component and its cycle rank is \(k\le4\). Up to subdivisions the possibilities are

| Rank | Reduced core | Nonzero characters read | Minimum graph vertices (marked mirror orbits) |
|---|---|---|---|
| 1 | a circle | 1 | 3 |
| 2 | three parallel edges (theta) | 3 | 5 |
| 3 | \(K_4\) | 7 | 10 |
| 4 | \(K_{3,3}\) | 15 | 15 |

This does not bound partial character banks, arbitrary subspaces carried inside a larger cycle space, or the size of a minimally dependent family. In particular it does not conflict with the prism construction.

## Proof: the girth bound meets the cubic excess ledger

After removing bridges, multiple nonempty components are impossible: two disjoint cycles would give an Eulerian set that is not a circuit. A cut vertex inside the remaining component would also give two edge-disjoint cycles, one through or inside each of two branches. Each incident branch must have at least two edges to the cut vertex, since no bridge remains. Thus the core has no cut vertex. If a vertex has four incident edges, choose the four and pair their other endpoints by paths in the connected graph without the vertex. Their mod-two union, with the chosen incident edges, is an Eulerian edge set of degree four at that vertex, impossible for a simple circuit. Hence the core is subcubic even if no degree bound was imposed.

A rank-one core is a circle. Otherwise compress all degree-two paths to obtain a connected cubic multigraph \(J\), with \(n\) vertices and cycle rank \(n/2+1\). It still has no two vertex-disjoint circuits, including multigraph circuits of length one or two. Choose a shortest circuit of length \(g\). It uses two incident edges at each of its vertices; there is no chord (that would yield a shorter circuit), so exactly \(g\) edges go from its vertices to the outside. The outside is a nonempty forest, because another circuit would be disjoint and the remaining incident edges cannot all be chords. If the forest has \(c\) components, its degree sum gives
\[
 g=(n-g)+2c,\qquad n=2g-2c\le2g-2.
\]
This excludes loops outright, and handles a multiplicity-two shortest circuit even when there are three parallel edges: in that special case both endpoints exhaust their degrees, so the entire graph is already the theta. With a double edge and no third parallel edge the outside is nonempty and the bound contradicts \(n>2\).

For a simple cubic graph with \(g\ge5\), two-step and deeper tree expansion contradict \(n\le2g-2\). Explicitly \(g=2r+1\) forces \(n\ge1+3(2^r-1)\) from one root, and \(g=2r\) forces \(n\ge2(2^r-1)\) from the two endpoints of one edge; any identification among these layers supplies a shorter cycle. These exceed \(2g-2\) for the stated range. For girth three the bound gives \(n\le4\), hence \(K_4\). For girth four it gives \(n\le6\), hence the unique triangle-free cubic graph on six vertices, \(K_{3,3}\). For the last uniqueness, the complement on six vertices is a union of cycles: it is either two triangles or a 6-cycle, and the latter has alternate vertices forming a triangle in the original graph.

Conversely each listed cubic core has no two vertex-disjoint circuits: in the theta all use the endpoints, in \(K_4\) a circuit has at least three vertices, and in \(K_{3,3}\) it uses at least four. In a subcubic graph an Eulerian edge set is a vertex-disjoint union of circuits, hence every nonzero set is a circuit in these cores. Subdividing every edge makes every circuit induced, since an edge-path not used by a circuit then has an internal vertex not on that circuit.

The minimum counts are sharp. For the theta every one of the three paths must have an internal vertex, since a direct edge is a chord of the circuit through the other two paths. For \(K_4\) and \(K_{3,3}\), each core edge is a chord of a Hamilton circuit omitting it: exhibit one such circuit, then use edge transitivity. Thus every core edge needs subdivision. Once each is subdivided, the minima are \(2+3,4+6,6+9\). The circle needs three vertices. Extra edges outside the cyclic core cannot reduce any minimum.

## Physical reading in a blue tournament

Use the [signed triangle-overlap realization](hadamard_blue_tournament_exact_mirror_xor_20261211.md) on each subdivided graph; maximum degree remains at most three. Independent fair signs on the graph project to uniform \(k\) cycle-sign bits. Each nonzero character is now read by the normalized marked packing \(0\) or \(2\) for its one induced circuit. The \(2^k-1\) outputs are the nonzero linear forms of the same \(k\)-bit input. Thus \(1,3,7,15\) is a genuine saturation sequence with a graph-theoretic stopping rule: rank five would force a nonzero cycle-space element that splits into multiple circuits, or cannot even be a single circuit. The stopping rule concerns permitted marked reading geometry, not a new exclusion in the unmarked Chan–Pak spectrum.
