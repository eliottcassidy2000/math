# The edge-product reset orientation price is a sum of induced excesses

This evaluates the minimum over orientations in the [bicyclic reset result](https://github.com/eliottcassidy2000/math/blob/d5144818b6ac43a4847e59e709321e4fc2b0ab8f/research/gauss-edge-product-phase-reset-bicyclic-core.md), for every connected graph with a cycle. It is an exact formula for the geometric-product multiplier cost, not necessarily for the best unrestricted nonnegative multiplier.

Order vertices by increasing pairwise coprime labels a_1<...<a_n. Write d=|E|−|V|, let S_i={i+1,...,n} for 0≤i≤n, and define
```
D_i = sum over components C of G[S_i] of max(0, |E(C)|−|V(C)|).
```
Then the minimum cost of the orientation correction is
```
sum_(i=1)^n (D_(i−1)−D_i)(a_i−1)
 = d(a_1−1)+sum_(i=1)^(n−1) D_i(a_(i+1)−a_i).
```
In particular all minimum-cost orientations have the same outdegree vector, even though their arrows can differ: outdegree at vertex i is 1+D_(i−1)−D_i. The price drops precisely when deleting the next label reduces positive excess in its current component. A forest or unicycle anywhere in the expensive induced subgraph carries no positive excess.

## Proof

Give vertex v one free slot and then deg(v)−1 paid slots of price a_v−1. An edge can be matched to a slot of either endpoint; matched edges point out from the corresponding vertices. A subset of slots is independent if its members can be matched to distinct edges. This is a transversal matroid: the exchange property follows by alternating paths between two slot matchings. The free slots are independent: orient a spanning unicycle cyclically on its cycle and toward the cycle off it, so each vertex has an outgoing edge. The full rank is |E| since every edge can choose an endpoint and that endpoint has deg(v) slots available.

Consider all free slots together with paid slots at the first i vertices. The matching deficiency on the edge side is
```
|E| − rank = max_(X subset S_i) (e(X)−|X|).
```
Indeed for an edge set whose endpoints are X, its size is bounded by e(X), and the slot capacity of X is one per expensive vertex and deg(v) per cheap one. If X contains a cheap vertex v, deleting v removes at most deg(v) edges and exactly deg(v) units of capacity, so the Hall deficit does not decrease. A maximizing X can therefore be entirely expensive. In a connected component C of G[S_i], any nonempty induced subset Y has e(Y)−|Y| at most the cycle rank of C minus one: cycles of the induced subset inject into the cycle space of C, and its component count is at least one. Thus the largest deficit in C is max(0,e(C)−|C|), attained by all of C or none. This proves |E|−rank=D_i.

The minimum-cost basis can be found by keeping the free slots and greedily adding affordable slots. At each price it fills the available rank, so it takes exactly D_(i−1)−D_i paid slots of price a_i−1. Conversely, any basis that does not fill an intermediate rank places at least one more slot strictly above that price; summation by parts shows its total price is strictly larger. The resulting basis matches every edge and uses every free slot. The displayed correction is the product of [a_i] to the powers D_(i−1)−D_i. Multiplying Q_G by it factors the result into nonnegative geometric sums along the chosen arrows.

For a connected bicyclic graph, d=1 and the single paid slot lands at the first vertex whose deletion leaves an expensive pseudoforest. The tree attachments never affect which core vertex this is. More generally, the vector of induced excess drops is a named-vertex invariant, stronger than the total excess d. A natural next comparison is when polynomial cancellation beats this orientation price.
