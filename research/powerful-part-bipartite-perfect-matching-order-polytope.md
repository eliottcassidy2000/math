# Powerful-part edge tails on bipartite graphs are governed by order polytopes

Let G be a fixed bipartite graph on distinct integer offsets, with a specified perfect matching A_i B_i, i=1,…,m. At every edge require the product of the two sitewise square-powerful parts to exceed T. Make a directed graph on the matched pairs by inserting i→j whenever B_i A_j is an edge (ignore loops). Contract its strongly connected components, and let s be their number. Then the density of the all-edge event is

    asymptotic in order to T^(−m/2) (log T)^s.

If the matching is unique, more is true. The directed graph is acyclic and defines a poset P. Relative to conditioning only on the m matching edges passing, the all-edge event has exact limiting probability

    number of linear extensions of P / m!.

Conditioned on all edges passing in this case, the A-side normalized log shares converge to uniform volume on the order polytope of P; the B-side shares are their complements. Every finite poset occurs by taking one matched pair per element and one B_i A_j edge per covering relation i<j.

## Cover face: a direct combinatorial count

The m matching-edge inequalities force total cover weight at least m. Assigning 1/2 to each vertex attains m, so on the optimal cover face all matching inequalities are equalities. Write the coordinates in pair i as (u_i,1−u_i) with u_i∈[0,1]. Every other edge B_i A_j requires exactly u_i≤u_j. Directed cycles enforce equality, and after contracting strongly connected components there are no further equality constraints: choose a strictly increasing number in (0,1) along a topological ordering of the quotient. Thus the dimension is s. The [optimal-cover-face theorem](https://github.com/eliottcassidy2000/math/blob/d8426e9931ab0e07f323417887aaf05d502e3a34/research/erdos367-935-fractional-cover-optimal-face-log-power.md) applies with τ=m and d=s, giving the displayed order.

A nontrivial directed cycle is exactly an alternating cycle with respect to the matching, which yields a distinct perfect matching by toggling its edges. Conversely the symmetric difference of distinct perfect matchings decomposes into alternating cycles. Hence uniqueness is equivalent to acyclicity, and the graph constructed from a poset does have a unique perfect matching.

## Exact relative constant in the acyclic case

Condition on the m matching-edge products clearing T. The square-carrier proof in the [disjoint aligned windows result](https://github.com/eliottcassidy2000/math/blob/6a82e649bcef6dc8a6e7ec183b622211d318c081/research/littlewood-erdos367-935-sliding-exceedance-catalan-tableaux.md) only uses disjointness of the sets of sites, not alignment or adjacency. Indeed its signed correction is summable at a weight above 1/2 for any fixed distinct offsets. Apply that proof with two sites per block: the limits are independent uniform (u_i,1−u_i), and the finite Euler factor cancels from the conditional law. Each cross edge passes in the limit exactly on u_i≤u_j. All equality boundaries have zero probability under the product uniform law, so the finite conditional events converge to the order-polytope event.

Almost surely the coordinates have distinct values. Their order is one of m! equiprobable permutations; the admissible permutations are the linear extensions of P. Conditioning therefore gives the stated probability and the uniform restricted measure. This is a natural-density result, not a pointwise maximum bound.

For example, a (2m)-vertex alternating path whose matching uses the two endpoint edges has a chain poset and contributes the factor 1/m!. A single even cycle has one strongly connected component and contributes one logarithm, recovering the [even-cycle flat direction](https://github.com/eliottcassidy2000/math/blob/06861abd8e847a47d62578bc2bd24b07ad5b87e5/research/riemann-powerful-parts-even-cycle-flat-mode.md) at the exponent level. In the directed-cycle case the zero probability under independent allocations explains why the conditional limit above cannot price the constant: an O(1) overshoot calculation transverse to the equality face is needed.
