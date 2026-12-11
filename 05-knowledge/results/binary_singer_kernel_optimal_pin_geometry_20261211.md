# Exactly which twelve coordinates recover the singular Singer kernel?

Continue [the repeated integral order-21 kernel](binary_cubic_singer_adjacency_unique_singular_palette_20261211.md). Over the unique singular palette \(Q=16\), an invisible correction is a \(3\times7\) integer zero-margin tile, repeated thirteen times. Here we keep the labels and ask which actual vertex reads restore it, and with what metric cost.

**Minimum and exact classification.** Twelve coordinate reads are necessary and sufficient for integral recovery. A set of twelve works exactly when its residues modulo 21 are distinct, and its complementary nine cells form a spanning tree of \(K_{3,7}\). Indeed the tile is an integer circulation on \(K_{3,7}\), oriented from the three side vertices to the seven side vertices. After deleting the declared reads, a cycle of unread edges would be an invisible circulation. If there is no cycle, nine remaining edges on ten vertices form a tree. Leaf elimination recovers every unread entry from arbitrary pinned integer values, because the sum of all vertex balance equations vanishes. Twelve are necessary by dimension. The number of successful labeled twelve-read sets on all 273 vertices is
\[
  3^6 7^2 \cdot 13^{12}=35721\cdot 13^{12}
\]
by the complete bipartite spanning-tree count. This is also exactly the determinant of the ambient kernel Gram matrix: the reconstruction minors for successful pins are \(\pm1\) and all other twelve-row minors vanish.

**Minimize amplification of one pin.** Given a successful tree \(T\), a unit reading in the pin \(uv\) and zeros at the other pins recovers the signed fundamental cycle at \(uv\), with squared ambient norm \(13(1+d_T(u,v))\). Every such distance is odd and at least 3. Thus no choice can do better than squared norm 52 for the worst single-pin input, or total squared column norm \(12\cdot52=624\). Both minima are attained exactly by trees of diameter at most 4. The necessity is that a path of length at least 5 contains opposite-side endpoints at distance 5, which are joined by a non-tree edge in the complete bipartite graph. Sufficiency follows because a cross-side distance in a tree of diameter at most 4 is at most 3.

For a complete bipartite graph with side sizes \(m,n\ge2\), the number of such trees is
\[
  mn+m(n^{m-1}-n)+n(m^{n-1}-m).
\]
The \(mn\) trees of diameter 3 have a central edge. A tree of diameter 4 with center on the \(m\)-side is adjacent from that center to every vertex on the \(n\)-side, while each remaining \(m\)-vertex chooses one parent there. Exclude the \(n\) choices where the parents all agree. The other side is symmetric. Thus the exact number of minimum-amplification twelve-read sets in the singular Singer graph is \(5229\cdot13^{12}\).

This is a fixed-coordinate recovery statement on the rational kernel. It does not claim the same tree choices repair the nonzero 2-adic Smith factors of the adjacency operator.
