# Sharp cycle costs for complementary-prime Frobenius banks

Let p_1,…,p_k be distinct primes, k≥2, P=∏ p_i and d_i=P/p_i. Consider connected nodal exceptional fibers with geometrically rational normalized components. Require the extension degrees supplying a point to be exactly the multiples of at least one d_i. Then the sharp minimum of the first Betti number of the geometric dual graph is
```
b_1 = 1 + (k−1)P − Σ_i d_i.
```
In particular degrees {6,10,15} force **30**, not just nine, independent cycles, and 30 is attainable. The 2-and-3 bank has sharp cost two, as in the [two-cycle classification](https://github.com/eliottcassidy2000/math/blob/62077d0278296a6f1bf45397868dab110d3a8283/05-knowledge/results/heraclitus_exceptional_fiber_graph_minimum_for_degree_schedules_20261212.md).

## Lower bound by charging the quotient spanning tree

Barycentrically subdivide the graph at every node to eliminate edge inversions. The orbit lengths of the new midpoint vertices are node degrees. The degree bank is exactly the union of multiples of the orbit lengths of *all* vertices of this divided graph: nodes supply their own points, and the normalization of any Frobenius-fixed geometric rational component is a genus-zero curve over a finite field and has a point. Thus every vertex orbit length is a multiple of some d_i, and, since the d_i are pairwise incomparable, at least one vertex orbit has length exactly d_i for each i.

Call a vertex orbit pure i if its length b is divisible by d_i but not by p_i. Such an orbit is not pure j for any j≠i. A parent orbit outside pure i has length a divisible by p_i: otherwise the only permitted d_j that can divide a is d_i, making it pure i. Consequently an edge orbit joining that parent to a pure i child has length e divisible by both a and b, and therefore e≥p_i b. The term e−b is at least (p_i−1)d_i=P−d_i. In general an edge orbit has length at least the length of either endpoint, because subdivision has made the two types of endpoints distinguishable.

Choose a spanning tree in the graph of orbits and root it at an orbit of length exactly d_1. Since the tree reaches an orbit of length d_i for each i>1, it has an edge that enters pure i from outside pure i. These charged edges are distinct. Descending the tree, count every child orbit of length b together with its parent edge orbit of length e; every uncharged tree term e−b is nonnegative. Discarding the extra nontree edge orbits can only weaken the bound. Therefore
```
b_1 = 1 − (# geometric vertices) + (# geometric edges)
    ≥ 1 − d_1 + Σ_{i>1}(P−d_i).
```
Subdivision changed neither the count of cycles nor the degree bank.

## Attainment by a residue-star graph

Use vertices j mod d_i in part i. For each i>1 include the P edges
```
(g mod d_1, g mod d_i) in parts (1,i),  g mod P.
```
They are distinct since lcm(d_1,d_i)=P. Frobenius shifts all residue labels by one, with vertex periods d_i and edge periods P. The graph is simple, has no inversions, and meets the prescribed bank. It is connected: a two-edge walk through part i changes a root label by d_i mod d_1, and gcd(d_1,…,d_k)=1. All vertices outside the first part attach to it. This gives Σd_i vertices and (k−1)P edges. The [line-orbit realization with prescribed edges](https://github.com/eliottcassidy2000/math/blob/1c7bef9647a190a0a616dfe601957a838dcc7548/05-knowledge/results/ramanujan_deligne_exceptional_fiber_any_frobenius_graph_20261212.md) constructs the corresponding projective nodal exceptional fiber over sufficiently large finite fields. In the {6,10,15} case there are 31 components and 60 nodes. Exact integer connectivity and orbit-size checks were also run for six prime banks, through {2,3,5,7,11} with 2,927 vertices and 9,240 edges.

This optimizes the geometry of the local read bank; it does not construct global distinct companions or show that the same minimum holds for non-nodal exceptional schemes.
