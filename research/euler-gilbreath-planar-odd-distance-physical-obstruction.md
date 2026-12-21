# Odd fault distance forces an extra cut budget in the planar wall graph

Use the [live-run planar graph](gilbreath-integer-live-run-planar-cycle-bank-optimal-physical-cost.md), with L live edges, and assume each query is individually insensitive to invisible cuts, so its support is an Eulerian edge set (a cycle-space vector). This is a restriction on robust banks, but includes the face construction. For distance d odd, let T be the vertices of odd degree in the live graph G (loops count twice). Then any such bank has total physical cost at least
```
d L + minimum size of a T-join in G.
```
A T-join is an edge subset whose odd-degree vertices are exactly T; it may be found by shortest-path matching of the odd vertices. The proof works without planarity whenever the read space is a graph's cycle space.

Indeed a unit fault in any live edge is visible in the target, so its column weight w_e is at least d. XOR all query supports. Every vertex has even total degree in that XOR because each query is Eulerian. Consequently the set of edges on which w_e−d is odd must have odd-degree set T, because d is odd. Its cardinality is bounded by the cost excess Σ(w_e−d), proving the bound.

If G has an odd-degree vertex, the naive dL bound is therefore strictly unattainable **within individually cut-invariant queries**, regardless of how many returns are allowed. If G is Eulerian the parity obstruction vanishes, but this by itself does not construct a distance-d bank: a decomposition of all edges into cycles need not span the cycle space. The known upper bound remains (d−1)L plus the minimum physical cycle-basis cost.

More generally the relevant lower bound for nonuniform mandated column weights b_e is Σb_e plus the minimum T-join for the subgraph of odd b_e (with extra edge costs weighted by their physical costs, if those are not all one). This records the missing cut relation after separate lower bounds on each live edge. If arbitrary XOR queries that are not individually cut-invariant are allowed, XORing all queries need not give an Eulerian support, so the T-join lower bound is not claimed for that larger model. No prime-side lower bound follows.
