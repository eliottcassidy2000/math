# Crypto 000180: sparse cyclic dial gluing and exact two-prime seam minimum

Read [README and ends.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000180-mapping-class-conjugacy-gi-equivalent), especially the all-pair CRT description of cyclic end permutations. We isolate the abstract congruence gluing problem, not an algorithm to find mapping-class conjugators.

## Exact sparse defect

Named dials have lengths n_i and offsets t_i mod n_i. A tested edge ij enforces t_i=t_j mod gcd(n_i,n_j). Write V_{p,h}={i:p^h divides n_i}. For a chosen test graph G, let c_{p,h} count connected components of its induced subgraph on V_{p,h}; ignore empty sets. Then the exact number of offset vectors passing all tested edges is

    ∏_p p^(Σ_h c_{p,h}).

Proof: use the prime-power CRT separately on every coordinate. At each p-adic digit level h, tested equalities identify that digit exactly along edges whose two endpoints both lie in V_{p,h}. The c_{p,h} distinct components have free digits, independently across levels and primes. Global synchronous offsets have count lcm(n_i), so the exact spurious-index factor is ∏_p p^(Σ_h(c_{p,h}−1)). In particular all passing vectors are synchronous iff every nonempty V_{p,h} is connected. This is stronger than checking the ordinary test graph's connectivity; it tracks prime-filtered components.

## Exact minimum for two primes, all valuations

Suppose all lengths have prime divisors among p,q. Write a=|V_{p,1}|, b=|V_{q,1}|, c=|V_{p,1}∩V_{q,1}|. The minimum number of tested pairs is

    max(a−1,0)+max(b−1,0)−max(c−1,0).

Necessity: any valid graph contains a spanning tree on each prime-positive set. Their common edges form a forest on the c common vertices, so can save at most max(c−1,0) edges.

Construction on the common vertices C: label i with (v_p(n_i),v_q(n_i)). Choose one representative for each distinct coordinatewise maximal valuation pair. Such maximal pairs can be ordered by increasing first and decreasing second coordinate; connect their representatives as a path. Attach each remaining vertex to a representative dominating its pair (including ties). For every first-coordinate threshold its maximal representatives form an interval/suffix of the path and every other selected vertex attaches within that set. Likewise for the second coordinate (prefix). Thus this one tree is connected on every nonempty threshold set inside C.

On p-only vertices form a tree by joining all to a maximum p-valuation vertex; if both shores are nonempty, link that maximum to a maximum p-valuation vertex of C. Every p threshold then has connected parts, and the joining edge is present whenever both parts are nonempty. Extend similarly on q-only vertices. This achieves the lower bound, including c=0 or 1. Dials of length one need no links.

Three primes already force cycles: lengths pq,pr,qr force all three edges, rather than two. Even if all three dials carry all primes, choose high-valuation pair sets {1,2},{1,3},{2,3} at the next levels to get the same obstruction. General minimum with three or more primes is not asserted here.

## Archive and peer crosswalk

* [Selfridge–Fermat 36×64 CRT phase graph fault budget](https://github.com/eliottcassidy2000/math/commit/d29e6e472be40a87aec3c9327f268e5741fde793): the physical compatibility graph is finer than marginal period; here each valuation level has its own required connectivity.
* [Cross-prime factor in cyclic permutation covers](https://github.com/eliottcassidy2000/math/commit/c55840994c5eda4608f314c2b18c0a80b8e2ea54): compatible cyclic residues and unit actions differ across primes. Our exact count concerns additive dial offsets only, not all automorphism group factors.
* [Exceptional-fibre cycle minimum by lcm spanning tree](https://github.com/eliottcassidy2000/math/commit/007f5fbe1489c25d29117fbe9b22a3cba4920392): one global spanning tree prices a weighted graph realization there. Here simultaneous nested prime supports admit a single shared part for two primes; an ordinary MST isn't enough once three supports force a triangle.
* Peer [three-primary unmarked full-order failure classification](https://github.com/eliottcassidy2000/math/commit/141f27ce1a105701c7df95613aa25636f680ab82) identifies a different first mixed-primary obstruction from subset sums. The three-dial triangle here is the corresponding graph-connectivity warning, not an equivalence between the two conditions.

Exhaustive four-dial valuation vectors in {0,1,2}², all 64 test graphs: 6561 vectors, exact minimum count agreed in every case. This establishes a mathematical cyclic gluing dictionary; no general conjugacy-runtime claim or global shtuka construction.
