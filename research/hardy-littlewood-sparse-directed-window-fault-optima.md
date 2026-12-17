# Sparse twin-window banks: exact one- and two-erasure edge counts

A [directed tapered probe graph](https://github.com/eliottcassidy2000/math/blob/82a969567b4d71ef71f0c100e11e45d4ca60bf07/research/hardy-littlewood-directed-window-holonomy-tournament.md) detects the marked discrepancy if and only if its component has a cycle with nonunit gain. For the present design problem every vertex must be protected, there is at most one probe per unordered pair, and all log marks are distinct. Distance d means that every mark is protected after any set of at most d−1 whole probe deletions. Unlike the [complete tournament fault result](https://github.com/eliottcassidy2000/math/blob/bfda31e1988ab110ffb7df8a6270ff8c36150ab0/research/hardy-littlewood-tournament-window-fault-distance-rook-grid.md), we count the minimum number of prepared channels. The following constructions work at **every placement of the log marks**:

| Target distance | Regime | Minimum channels |
| --- | --- | --- |
| 2 | n≥4 | n+1 |
| 3 | n≥12 even or n≥13 odd | ceil(3n/2) |

Distance 2 tolerates one erased channel. Distance 3 tolerates two erased channels or one wrong channel for testing against the zero model. Here the signed distance only designs a bank of equivalent tests; no estimate for actual twin primes is supplied.

## One deletion: use three distinct path gains, not a tournament

Each vertex needs degree at least two, otherwise isolating it costs at most one deletion. With exactly n edges the graph would be a union of cycles, and deleting a single edge of any such cycle leaves a whole component blind. Thus at least n+1 edges are required.

Let a,b be the two extreme log marks. Join them by three internally disjoint paths using all vertices: a direct edge, a two-edge path with one intermediate mark, and an increasing path through the remaining n−3 interior marks. Orient the direct edge right, orient every edge of the two-edge path left, and orient the third path with at least one right and one left edge. For a path traversed from a to b, the signed sum of the arrow lengths is respectively b−a, −(b−a), or strictly between the two (all lengths are positive, and the path is spatially increasing). Thus any two of the paths form a cycle of nonunit gain. After one deletion, the rest of the graph stays connected, including the two surviving pieces of the cut path, and two whole paths remain. The bank has exactly n+1 edges and distance 2.

## Two deletions: a prism with three independent witnesses

Minimum degree three is necessary, since the adversary may isolate a named vertex. This implies ceil(3n/2) edges.

For n=2k, k≥6, take the prism C_k × K₂: two k-cycles and k spokes between matching positions. It stays connected after two deletions. If both deletions hit one rim, the other rim connects every remaining spoke. If at most one hits either rim, both rims remain internally connected and at least one spoke survives. The squares between successive pairs of positions (0,1), (2,3), (4,5) are edge-disjoint. Orient each of these three squares as a directed cycle and choose the other directions arbitrarily. Every directed cycle has gain strictly less than 1 since it is traversed along its arrows, regardless of its coordinate order. After at most two edge deletions, at least one of the three squares survives, and the surviving graph is connected. This is an optimal bank of 3n/2 channels.

For n=2k+1, k≥6, start with the preceding prism. Replace a rim edge ab outside the three protected squares by a−w−b, and insert a third edge from w to any old vertex other than a,b. No previously protected square is affected. To check 3-edge-connectivity, take a cut with old vertices on both sides. Replacing ab by the path never decreases the number of crossing edges (and the extra edge cannot hurt); the old cut crossed at least three. A cut with all old vertices on one side simply isolates w and has three crossing edges. The edge count rises by two, precisely ceil(3n/2). The same three cycle witnesses give the distance.

## Structural comparison

This is edge redundancy rather than relay overlap. The theta construction uses a signed span separating all three receipts through the same two endpoints. The prism uses three edge-disjoint directed squares, each an orientation-sensitive certificate; adding the odd mark preserves every witness rather than recomputing the orientations. At fixed spacings, any receiving set containing a good cycle gives the square-root stability in the cited holonomy argument. These channel counts are combinatorial; the implied stability constant may depend on the spacings.
