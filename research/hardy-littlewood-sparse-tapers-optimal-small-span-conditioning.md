# Sparse taper banks can attain the universal small-span conditioning bound

The [exact sparse channel counts](https://github.com/eliottcassidy2000/math/blob/0d17df7eb46de3d6080e23e105d376852a292827/research/weil-hardy-littlewood-sparse-taper-exact-full-distance-table.md) optimize erasure distance. The [four-mark conditioning problem](https://github.com/eliottcassidy2000/abstract-structures/blob/fefd17eb6651ec5bebf703ee899b736d18684151/abstract-concepts/four-mark-taper-optimal-small-span-conditioning.md) asks in addition how large an endpoint error a collection of small residuals can hide. These objectives can be met simultaneously: with optimal channel count, the smallest possible leading amplification is **1/B**, where B is total log span, in the following regimes:
```
d=1 : n≥4;      d=2 : n≥8;      d=3 : n≥12;
d≥4 : n≥8d+1.
```
Here d−1 whole probes may be deleted. For the claimed upper bound placement and directions are chosen in advance, jointly with the graph; the result is not a claim for prescribed spacings or for full weighted observations at nonzero noise. It concerns the endpoint-equation inverse, not a new twin-prime estimate.

## Lower bound and the sufficient certificate

For a retained arc i→j the exact endpoint residual is R_ij=F_i−exp(−|x_i−x_j|)F_j. Define amplification after deletions as the supremum of ||F||∞/||R||∞. Taking all F_i=1, every residual is at most 1−exp(−B), independently of the graph. Thus the worst amplification is at least 1/(1−exp(−B)) = (1+O(B))/B.

Build witnesses from directed even cycles. Place their two shores in tiny clusters near the opposite ends of the span, with each cross edge length B−O(B²), using distinct marks throughout. These two shores need only consistently color the witness edges, not the entire graph. For an intact directed cycle of l edges, each starting vertex obeys
```
(1−exp(−sum edge lengths)) F_i = sum of l residuals with coefficients in (0,1].
```
Hence the bound on the cycle is [l/(1−exp(−l B+O(B²)))] ||R||∞ = (1+O(B))||R||∞/B. Propagating along a path to the witness multiplies by at most exp((n−1)B) and adds O_n(1)||R||∞, retaining the same leading constant. It suffices that every surviving component has an intact witness; if the graph stays connected, one intact witness is enough.

## Channel-optimal constructions

* **d=1.** Place a directed square with two opposite shores and attach the remaining marks as a tree. This uses n edges.
* **d=2.** Use two directed squares, connected by a bridge path carrying every remaining vertex. This uses n+1 edges. Cutting a bridge leaves a square on each side. Cutting elsewhere leaves the bank connected and the other square intact. Both squares admit the same two-cluster assignment. The usual theta construction did not need a bipartite near-maximal-span certificate.
* **d=3, n even.** Let n=2k. If k is even, use the bipartite prism with three edge-disjoint directed squares as in the [original sparse construction](https://github.com/eliottcassidy2000/math/blob/fef873058be061c7860b031d01bccde6b36e69e7/research/hardy-littlewood-sparse-directed-window-fault-optima.md). If k is odd, take the n-cycle plus antipodal matching: all edges cross the even/odd coordinate shores. It is 3-edge-connected since a cut crossing only two rim edges has a contiguous shore, and a nonempty proper cyclic interval with both shores nonempty cannot be invariant under the antipodal matching. The squares on (i,i+1,i+1+k,i+k), i=0,2,4, are vertex-disjoint. Orient them cyclically. The odd-n case is obtained by inserting a vertex into one nonwitness edge and adding a third incident edge, as in the original sparse construction. It does not change a witness edge. In all cases the cost is ceil(3n/2).
* **d≥4, n even.** On the cyclic n marks take steps ±1,±3,…,±(2 floor(d/2)−1), plus the antipodal matching if d is odd. All specified steps are distinct under the size restriction. This graph is d-regular and d-edge-connected by the vertex-transitive cut-shore argument in the [exact sparse table](https://github.com/eliottcassidy2000/math/blob/0d17df7eb46de3d6080e23e105d376852a292827/research/weil-hardy-littlewood-sparse-taper-exact-full-distance-table.md). Take directed squares on (5j,5j+1,5j+4,5j+3) for j=0,…,d−1. They use only steps 1 and 3 and are vertex-disjoint, so they share the even/odd two-cluster assignment. At most d−1 deletions leave the graph connected and at least one square intact.
* **d≥4, n odd.** Start from the even-order construction on n−1. Subdivide floor(d/2) disjoint unseen rim edges in the unused tail through the same new vertex w. If d is odd, add one more edge from w to a fresh old neighbor. For any cut with old vertices on both sides, replacing old edges by their two-edge paths never decreases its crossing count: every old crossing has exactly one crossing replacement, and all replacement edges are distinct. A cut solely isolating w crosses d edges. All d witness squares are retained. The edge count grows by ceil(d/2), so the final graph uses exactly ceil(dn/2) edges.

Thus across both channel count and leading amplification, the two-cluster use of even witness cycles attains the lower bounds together. The extra degrees or connecting edges need not be quantitatively informative themselves, as long as every surviving mark can still reach a witness.
