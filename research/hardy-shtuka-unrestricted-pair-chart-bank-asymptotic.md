# A sharp leading size for an unrestricted all-prime pair-chart bank

On consecutive integer addresses 0,...,n−1, the smallest fixed collection of **pairs** that enforces every integral pair interpolation test, simultaneously at all primes, has size
```
(1+o(1)) n²/(2 log n).
```
No anchoring of charts and no already-settled Newton orders are assumed. More precisely, the minimum differs from the size of the explicit all-prime-power-gap bank by at most O(n^(3/2)/log n). This complements the [larger stagewise chart packing problem](https://github.com/eliottcassidy2000/math/blob/5aaa8232aecd80ce177ea2e22eaca7811ce07075/research/absolute-shtuka-common-puncture-bank-prime-packet-packing.md), not an unrestricted lower bound for triples or larger charts.

## Exact connectivity test for any integer addresses

A selected pair ij asks for a slope in Z, so it requires the report difference to be divisible by |a_i−a_j|. For each prime p and each h≥1, every cluster of addresses congruent modulo p^h must be connected by selected pairs internal to that cluster. If so, add report differences along an internal path to recover any missing divisibility. Conversely, if a cluster is disconnected, set the reports at p to be p^(h−1) on one component and zero elsewhere. The selected pairs of p-adic valuation ≥h stay within a component or within a different residue cluster; all lower valuations are automatically paid. A missing cross-component pair fails mod p^h. To realize this with integer reports satisfying all other primes, multiply the entire report vector by the least common multiple of the prime-to-p parts of the selected address differences. This multiplier is a p-unit.

In particular, at one prime the exact minimal pair bank is one maximum-valuation spanning tree per nonsingleton residue class modulo p. Kruskal's descending algorithm connects each deeper congruence cluster before leaving it, and the first-layer connections already force the matching edge-count lower bound. To enforce a single bank at all primes, an edge can pay for multiple trees only when its distance has those primes as factors.

## Consecutive addresses and the asymptotic

For each prime p>sqrt(n−1), the first-level clusters require at least n−p selected edges with distance divisible by p (for p≤n−1). A selected edge cannot pay for two such primes since its distance is at most n−1. Hence the lower bound is
```
L(n) = sum_{sqrt(n−1)<p≤n−1} (n−p).
```
For an upper bound keep every pair at prime-power distance p^h≤n−1. Every congruence cluster mod p^h is then connected along successive gaps p^h. This gives the exact explicit size
```
U(n) = sum_{p^h≤n−1, h≥1} (n−p^h).
```
The omitted small primes and proper powers contribute at most O(n^(3/2)/log n) in total. Partial summation with the prime number theorem gives sum_(p≤n)(n−p)~n²/(2 log n). This yields the claimed leading term and additive shortfall without assuming that different small primes cannot share a chart.

The result concerns checks equivalent to *all pairs*, not the stronger demand that they force global polynomial integrality. For example a two-puncture Smith factor can survive even after all pairs pass, as in the [unit-distance example](https://github.com/eliottcassidy2000/math/blob/5890d3ab27c3e5bf2f6c6a098dde2d8d046407d3/research/hardy-shtuka-two-mark-punctures-exact-obstruction.md).

### Tighter explicit bounds without keeping redundant prime-power edges

For each prime p≤n−1, run Kruskal on its prime-power edges in **descending exponent** order, keeping only edges that join distinct components. At every exponent h, the edges of length exactly p^h already connect each class modulo p^h when all such edges are allowed. Kruskal therefore retains the needed connectivity at every level. Each prime uses exactly n−p edges. Taking their union yields the sharper upper bound `sum_{p≤n−1}(n−p)`.

For a sharper lower bound, for every prime p define q_p to be its smallest power strictly larger than sqrt(n−1), and retain it only if q_p≤n−1. The q_p-level clusters require n−q_p selected edges. Since q_p q_l>n−1 for different primes, no edge can serve two of these requirements. Thus `sum_{p:q_p≤n−1}(n−q_p)` is a valid lower bound, including the higher-layer contributions of smaller primes. The gap between these tightened bounds is `sum_{p≤sqrt(n−1)}(q_p−p)` (every such q_p≤n−1), still O(n^(3/2)/log n).
