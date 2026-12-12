# Two exact distances in the regular cyclic-triangle code

Sharpen [Gauss's DRT error-distance theorem](https://github.com/eliottcassidy2000/math/commit/b1e82ec760aabe4ef29e434152bf379876b45974) when the rival is also regular. Let T be a doubly regular tournament on \(n=4d-1\ge7\), and compare labeled cyclic-triangle records, modulo reversal. Then the minimum positive distance to a regular rival is exactly **\(6d-6\)**. The closest rivals, modulo reversal, are precisely reversals of the three arcs of one directed triangle. For \(d\ge3\), the second distinct positive distance is **\(8d-4\)**. Reversing the four arcs of any directed four-cycle attains it; for \(d\ge4\) these are all its witnesses modulo reversal.

## Cost of every partially changed star

Let F be the set of arcs whose orientation changed. At a vertex v, regularity demands that the number k of changed incoming spokes equal the number of changed outgoing spokes. In the cyclic-triangle linkage graph at v, the two spoke classes have size \(2d-1\), and each spoke has degree d. The edges of the linkage graph crossing the cut F are exactly cyclic triangles of T with opposite flip flags on their two spokes at v. Across all vertices each mixed cyclic triangle is counted twice. It is lost, whereas the cyclic triangles with all three flags equal are retained. Since both tournaments have the same score sequence, they have equally many cyclic triangles: the number of transitive triples is the sum of \(\binom{\mathrm{outdeg}(v)}2\). Thus the full triangle-record distance equals the **sum** of the local linkage cut sizes.

At a vertex that is neither fully flipped nor unflipped, complement its local cut if needed to take \(1\le k\le d-1\). The smaller shore has k vertices in each spoke class and at most \(k^2\) internal linkage edges. Its cut costs at least
\[
2dk-2k^2=2k(d-k)\ge2d-2.
\]
There cannot be both a fully flipped vertex and an unflipped vertex: their common arc would have contradictory flags. If there is any unanimous vertex, reverse the rival if needed so every such vertex is unflipped. The support is then confined to the partially flipped vertices and is balanced at each. Every nonempty balanced directed support contains a directed cycle and hence at least three vertices. If there are no unanimous vertices then all n are partial, so the same conclusion holds.

## The first two positive distances

With exactly three partially flipped vertices, after the optional reversal the balanced support is a directed triangle. Its two changed spokes at each of the three vertices are linked to each other and the local size is \(2d-2\). This achieves \(6d-6\), strictly smaller than the lower bound for four or more partial stars. Such a triangle exists in every nontransitive regular tournament of this order.

With exactly four partial vertices the support is a directed four-cycle: the degree of each vertex in a balanced simple subgraph on four vertices is even, nonzero, and at most three. For a directed four-cycle, each of its two opposite diagonals makes exactly one of the corresponding two successive length-two paths cyclic. Therefore exactly two of the four vertices have linked changed spokes, with local cost \(2d-2\); the other two have local cost \(2d\). This gives \(8d-4\).

A regular tournament on at least seven vertices has a directed four-cycle. Choose a cyclic triangle. If an outside vertex has mixed contacts with it, insert that vertex between consecutive triangle vertices to obtain a four-cycle. Otherwise every outside vertex lies wholly above or below the triangle. Both classes must be nonempty, because a nonempty regular-tournament cut cannot point entirely one way (sum the equal indegrees and outdegrees on its shore). For the same reason some edge goes from the below class to the above class. That edge with a suitable directed triangle edge closes a four-cycle. Finally, five or more partial stars cost at least \(10d-10\), which is at least \(8d-4\) for \(d\ge3\), strictly so from \(d=4\). This proves the claims, with no claim about the second distance at \(d=2\) or the equality classification at five partial stars for \(d=3\).

The structural rule is to keep both legs of every changed star. Regularity forces a balanced change on those legs, so its local cyclic-triangle loss is stronger than an unstructured erasure bound. These distances concern the labeled triangle record, not physical six-cycle probe counts.
