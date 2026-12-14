# Erdős #25: a degree-energy test for prime-pair boards

The [product Ferrers atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/67c5e60403e60481083fa7e600afeca72ea5adbc) controls incomparable profiles by ordering their pieces. For boards supported on prime pairs there is another exact test with no row order. Its variable is weighted overlap at a shared endpoint, not the number of row types.

Take disjoint prime banks P,Q, one fixed residue a_p modulo each p in P and b_q modulo each q in Q (these may vary arbitrarily with the prime), and a simple bipartite graph E. Edge pq means the simultaneous congruences, with activation at the physical modulus pq. For a finite edge set F put
```
M = Σ_(pq∈F) 1/(pq)
D_p = Σ_(q:pq∈F) 1/q,     D_q = Σ_(p:pq∈F) 1/p
V = Σ_p D_p²/p + Σ_q D_q²/q.
```
If there are finite F with M→∞ and V=o(M²), then the activated set has natural density one, hence also logarithmic density one. Conversely if the full sum of reciprocal edge moduli converges, the activated set has natural density equal to its Haar value, regardless of weighted degrees. In particular the question has a complete answer in this subclass when all weighted degrees are uniformly bounded. No comparison between entire profiles is needed.

For the divergent case, let X_v be the Bernoulli indicator of the specified residue modulo v. On Haar these are all mutually independent by CRT. Put Z=Σ_(pq∈F) X_p X_q. Then E Z=M and
```
Var Z ≤ M + V .
```
Indeed disjoint edges have zero covariance; ordered pairs of distinct edges at a common p have covariance (1/p)(1−1/p)/(qq′), and similarly at q. Chebyshev gives Pr(Z=0)≤(M+V)/M². Each fixed F is periodic, and activation changes only a finite prefix, so its Haar density is also its natural density. These finite lower bounds transfer to the whole activated board. For a uniform weighted degree bound B, V≤2BM.

In the convergent case every activated congruence modulo m contributes at most 2X/m points through X when m≤X, and none otherwise. Thus the upper natural density of any tail is at most twice its reciprocal sum; finite-prefix periodic densities converge to Haar by monotone convergence. The same proof works for arbitrary single representatives when their modulus reciprocals sum absolutely. Activation is crucial to that estimate.

**Local-to-global example without nested rows.** Partition each of two prime banks of divergent reciprocal sum into disjoint finite packets P_i,Q_i, each of reciprocal weight in [1,2], using successive accumulation. Such banks can be formed by alternating packets in the full primes. Put in blocks P_i×Q_i and P_i×Q_(i+1), with i≥1. The graph is connected, every weighted degree is at most 4, and each diagonal block contributes at least 1 to M. Away from neighbors the row profiles are distinct and incomparable modulo Haar; even adjacent distinct profiles each have their own prime coordinates. The conclusion holds for arbitrary per-prime choices of the residues, not just two common anchors. This example needs only the CRT and the divergence of prime reciprocals.

The theorem can also be applied after deleting any collection of edges: a subgraph passing the variance test already forces the full board to have density one. It does not settle divergent boards whose entire expectation is carried by rare high-degree endpoints.
