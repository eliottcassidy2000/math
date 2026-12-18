# Acyclic orientation entropy deletes mixed folded-address exceptions

Euler's [weighted row rule](https://github.com/eliottcassidy2000/math/blob/7e97633dc4fc7528694bc6997f607849a9823766/research/hardy-littlewood-folded-exceptions-weighted-row-entropy.md) charges all edges to one shore. Both shores are available if the choice of charge is marked edge by edge. This strictly improves even taking the better of the two whole-shore rules.

Use the same four switch sectors and normalized actual-twin carry measure. Let L=log X, and let E be any moving bipartite graph on the two folded address sets. Give each address its sector harmonic weight w(v): G(v)/v when switched, log(v)G(v)/v when unswitched, with G as in the cited theorem. Orient every edge toward either endpoint, and let d(v) denote the number charged to v (call this the loaded degree). Then
```
μ_X(E) ≪ L^(-2) min_orientation Σ_v w(v) log(1+d(v)) + X^(-1/8)L³.
```
Indeed split E by the charged shore. Apply the row bound to the first part and its exchanged-coordinate version to the second. The sieve proofs of that exchanged version use the same two offsets and local factors. They bound the given positive weights, with no conditional factorization of prime values.

## Exact acyclic reduction and degree caps

One may take a minimizing orientation **acyclic**. In coordinates v, the convex hull of load vectors is the Minkowski sum of the line segments [e_u,e_v] over edges {u,v}. The separable objective is concave, so a minimum is attained at some vertex of this polytope. Expose it with a generic linear functional whose vertex-coordinate values are distinct: each edge is forced toward its endpoint with greater value, hence an acyclic orientation. Equivalently minimize over removal orders, charging each edge to the first endpoint removed. The optimum F on any induced subgraph H obeys the exact recurrence
```
F(H)=min_(v∈H) [ w(v) log(1+deg_H(v)) + F(H−v) ],   F(empty)=0.
```
This does not assert that a greedy choice of the first vertex is optimal.

Separately, for any integer capacity K, an orientation with every load at most K exists iff e(H)≤K |V(H)| for every subgraph H. To see this, match edge-items to K slots at either endpoint; Hall is exactly the indicated condition, since it suffices to test the subgraph made by a set of edges and their incident vertices. Thus any family of subpower pseudoarboricity is negligible, even with large degree on both shores. One may also use heterogeneous capacities: replace K|V(H)| by the sum of the vertex capacities. These orientations need not themselves minimize entropy or be acyclic, but the entropy bound applies to them.

## Strict separation from both whole-shore rules

Fix α,β>0 with α+β<1/2. Use the sector with both marks switched. On the first shore take centers a=6r, on the second b=4r, for r≤X^α coprime to 6. Each center selects K=floor(X^β) distinct leaf neighbors on the other shore, and use all leaves distinct there. For left leaves use a=6p and for right leaves b=4p with primes p in [X^γ,2X^γ], α+β<γ<1/2. There are enough by prime harmonic density (or the prime number theorem). The graph is a disjoint union of stars, and gcd(a,b)=2 on each edge. The factors 6 and 4 keep the two-adic and mod-3 cofactor gates consistent with n,n+2 both prime: n+3 can have valuation 2 at 2, n+1 valuation 1 at 2 and valuation 1 at 3, while n+3 is not divisible by 3. This is only eligibility, not a claim that the graph has any twin starts.

Charging everything to either fixed shore costs at least c log(X^β) Σ_(r≤X^α,(r,6)=1) 1/r ≫ L²: that shore has harmonic mass on its star centers. Charging instead to the leaves costs O(L), since the load is 1 and total harmonic weight on the two shores is O(L). Thus the actual deletion bound is O(1/L) despite neither whole-shore entropy test tending to zero. The conclusion is deletability, not a lower bound or Hardy–Littlewood asymptotic.

Archive parallels: [the Dickman jump zonotope](https://github.com/eliottcassidy2000/math/commit/ea683c6ecf5fdfd647f8c221345c64e6060fed93) isolates mixed directional constraints; [toothpick contact gradients](https://github.com/eliottcassidy2000/math/commit/85d1d3c9d759dd8044c7e1584ff7252b8d88a094) make edge ordering and vertex potentials explicit; [Erdős #50's event-preserving Vitali deletion](https://github.com/eliottcassidy2000/math/commit/c66bda22c3427d0c611000ecedd31657037e7df8) shows why deletion must keep the original arithmetic weight and event visible.
