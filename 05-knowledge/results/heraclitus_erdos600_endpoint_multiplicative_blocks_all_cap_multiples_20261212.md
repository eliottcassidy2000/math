# Endpoint multiplicative blocks for every integer cap multiplier

2026-12-12. **PROVED, on arbitrarily large blocks, not all orders.** Extends [Kaczynski's full blocks of ratio strictly below two for caps one and two](https://github.com/eliottcassidy2000/math/commit/a17e205446eab2510d1c6936d9303d27d111c048). Use F_k(n) for the [extremal function with every edge in a triangle and with at most k pages](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), and e(n,k+1)=F_k(n)+1.

For every fixed integer k≥1, integer r≥2 and ε>0 there are arbitrarily large integers N for which **every** n∈[N,rN] satisfies
```
e(n,rk+1)/e(n,k+1) − 1 ≥ 1/[log(n) (log log(n))^(1+ε)].
```
For k=1,r=2 this includes the endpoint ratio two. It does not settle the ratio-one question or claim blocks for consecutive caps higher than one and two.

**Exact-size multiblowup.** At target m between n and rn, write m=an+d, 0≤d<n. Start at an extremal cap-k graph. Lift each vertex to an independent class of size a, except a uniformly chosen d-set lifted to size a+1. Each lifted edge has at least one page and at most rk, because it projects to an old edge and each common-neighbor class has at most r vertices. A particular old edge has expected lift
```
a²+2ad/n+d(d−1)/(n(n−1)) = (m/n)² − d(n−d)/(n²(n−1)).
```
Consequently F_(rk)(m)/m²≥(1−O(1/n))F_k(n)/n². This also holds for n≤m≤r(n+1): when m>rn take the exact r-fold blowup and pad by at most r isolated vertices, multiplying the normalized density by (rn/m)²=1−O(1/n). The pairwise term in the expectation matters; bounding it away by zero does not give summable normalization losses on proportional-sized steps.

**Endpoint chain.** If every sufficiently late [N,rN] contains a bad order, start at one such order n₀. From n_i take the *largest* bad integer ≤r(n_i+1) above n_i; it exists by the interval assumption at N=n_i+1. Maximality implies n_(i+2)>r(n_i+1), since n_(i+2)>n_(i+1) is bad. Thus each parity subsequence grows at least geometrically, even though a single step may grow by only one. Put f(n)=F_k(n)/n² and g(n)=(F_(rk)(n)−F_k(n))/F_k(n). The exact-size inequality gives
```
(1+g(n_(i+1))) f(n_(i+1)) ≥ (1−O(1/n_i)) f(n_i).
```
The losses are summable, as are the g values on bad orders: g(n) is at most twice the ratio gap for F_k(n)≥1, and log n_i grows at least linearly in i. Hence iteration gives a strictly positive lower bound on f(n_i). But f(n)→0: cap k bounds the total triangles by kF_k(n)/3=O(n²), so the [triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17) removes o(n²) edges to hit every triangle. Since each removed edge hits at most k and there were at least F_k(n)/3 triangles, this forces F_k(n)=o(n²). Contradiction.

The mechanism is the combination of a summable exact-size repair loss and a maximal-successor rule yielding geometric progress every two steps. A fixed multiplicative cushion at every single step is unnecessary.
