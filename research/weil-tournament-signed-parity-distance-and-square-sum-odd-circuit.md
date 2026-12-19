# Exact arc-flip distance with the hidden parity bit retained

On a labeled tournament mark both its vector of outdegree parities and its backward-arc parity relative to the label order. Between two states let S denote the difference of the first marks (an even subset of labels) and t the difference of the second bit. An edit set F of arcs is legal for the transition iff its underlying graph has odd-degree set S and |F|≡t mod 2. This adds the sign bit to the [Petersen two-flip shell](https://github.com/eliottcassidy2000/math/blob/2eea7a69eea598e1ccb72e48cbaa9208ed4d3172/research/tournament-odd-even-parity-metagraph-petersen-two-flip-shell.md).

For n≥3 and |S|=2k, the least number of switches and number of distinct least edit sets are:

* t≡k: k switches and (2k−1)!! perfect matchings on S (the k=0 count is one).
* k=0,t=1: three switches and C(n,3) triangles.
* k>0,t≠k: k+1 switches. The number of edit sets is
  (n−2k)·C(2k,2)·(2k−3)!! + (2k)·C(2k−1,3)·(2k−5)!!,
  where the second summand is zero for k=1 and (−1)!!=1.

**Proof.** At least 2k degrees are positive so at least k edges are needed. Equality forces a perfect matching. To change parity while S is nonempty, one more edge is possible: choose the middle point of a two-edge path outside S when one exists, or use a three-star centered in S when all labels lie in S. For exactly k+1 edges the surplus degree is two; either one outside vertex has degree two, or one inside vertex has degree three. All other positive degrees are one, so the two constructions exhaust the cases and give the counts. For empty boundary the smallest odd even-degree graph is a triangle. Each optimal edit set gives precisely (number of switches)! optimal ordered routes.

For Petersen disjoint pairs, S has four names. Unmarked distance two has the known six ordered routes; forcing the opposite sign instead gives distance three and ten edit sets, hence sixty ordered routes. Six are a two-edge path through the remaining name plus a disjoint edge, and four are three-stars on the four changed names.

## The even-size deletion kernel has an exact edit cost

The change of the backward parity in the deletion of vertex v is t+1_{v∈S}. Thus to keep **every** named deletion bit while changing the global bit, S must be the entire vertex set. This is impossible at odd n. For n≡2 mod 4 the exact least cost is n/2 (a perfect matching); for n≡0 mod 4 it is n/2+1 (a three-star plus a matching on the remaining n−4). This sharpens the [star obstruction](https://github.com/eliottcassidy2000/math/blob/62b8a5545b174ef91b54e47098e79a9c761b9727/research/weil-cubic-parity-voronoi-petersen-and-tournament-deletion.md), which gave a witness but not the least cost.

## Restricting the edit edges to square sums prices the odd circuit

For any allowed edge graph G, with empty boundary, an odd edit set exists iff G has an odd cycle. Every even-degree subgraph decomposes into edge-disjoint cycles, so its minimum odd size is the odd girth, or infinity if bipartite. In the square-sum graph Q_n, the minimum is infinity through n=14, 5 from n=15 through n=29, and 3 from n=30 onward. Witnesses are the pentagon 1−3−6−10−15−1 and triangle 6−19−30−6. A finite parity-double-cover breadth-first replay at n=14,29,30 gives respectively no odd return, shortest 5, and shortest 3; nesting handles every intervening and subsequent n. This is edge-count parity of the *edit set*, not parity of each square sum, which is a coboundary and vanishes along every cycle. It is unrelated to the convergence of the prime difference wall.

The complete-graph distance and edit counts were separately verified for all 120 marked differences on n=3,4,5,6 by enumerating all edge subsets. Archive mechanisms: the [cube parity factorization](https://github.com/eliottcassidy2000/math/blob/03da623a9d5f638fcf1dd2486cdb1cc8196876ba/research/hadamard-tournament-phase-quotient-cube-petersen-factorization.md) retains the sign of an odd quotient loop; the [square-sum port audit](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/session211/square-sum-port-bridge/PROOF.md) keeps physical edges before aggregation; the [Gilbreath mixed retag block](https://github.com/eliottcassidy2000/math/blob/9599cdaffe7dbc7563f775c46af8ff53be50682b/research/littlewood-gilbreath-three-line-mixed-retag-prime-gadget.md) illustrates why constraints with the same total costs can depend on the actual allowed edges.
