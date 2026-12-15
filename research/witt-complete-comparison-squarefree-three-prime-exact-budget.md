# Complete allowed-pair clock comparison is easy at three squarefree primes

The [three-prime unit-cost hardness result](https://github.com/eliottcassidy2000/math/blob/b3cf8369dc8b5827431253f5bccbf7fcc8a6f8a5/research/witt-clock-bundled-comparison-three-prime-unit-cost-hardness.md) needs a prescribed restricted graph of allowed comparisons. If **every pair is allowed**, at most three squarefree coefficient primes gives an exact linear-time budget and a direct construction. This is about the universal bank for named supports, not the optimization of how many digits to retain. It also treats two-prime membership with an arbitrary number of primes.

Let S_i be the nonempty chart support of prime i, ignore charts of order one, and let N be the number of remaining charts. Each support must induce a connected subgraph.

1. If a chart belongs to all the active supports, the exact optimum is N−1: compare it to every other chart. Every feasible bank is globally connected on those charts because each chart shares a support with this common chart.
2. If every chart belongs to at most two supports, write H for the simple graph on the active primes with ij present iff S_i and S_j intersect. Let c be its number of components and β₁(H)=|E(H)|−|V(H)|+c its cycle rank. The exact budget is
```
sum_i (|S_i|−1) − sum_(i<j) max(0,|S_i∩S_j|−1)
 = N−c+β₁(H).
```
With exactly three active primes and no common chart, Rule 2 always applies. Thus the only surcharge over a forest is one comparison when all three pair intersections are nonempty. This is the same triangular obstruction that prevents the three induced subtrees of one tree from intersecting pairwise without a common point.

## Matching lower and upper bounds for two-support membership

Each support needs at least |S_i|−1 edges. An edge is read by two supports only when both endpoints are in the same set S_i∩S_j. An optimal bank cannot contain a cycle within such an intersection: removing one cycle edge leaves both supports connected and affects no other support. Thus at most |S_i∩S_j|−1 edges can receive the double credit for that pair. Summing the individual support lower bounds and subtracting these maximum credits gives the asserted lower bound.

To attain it, first build any spanning tree within each nonempty pair intersection. In each support S_i, these local trees and its singleton chart types give disjoint connected pieces. Join one representative of every piece to a chosen representative with comparisons of that same support. Every edge used at this step is single-credit: if its endpoints also shared prime j they would already lie in the same intersection piece. Operations in the different supports therefore do not interfere. The number of writes is linear in the number of charts plus the number of occupied intersection types; no complete adjacency list is required. When there are no active charts the cost is zero.

For three primes this draws a sharp distinction with the [independent NP-complete bipartite allowed-pair case](https://github.com/eliottcassidy2000/absolute-shtuka/blob/98370cbafdbf6e833658f711f0b621544256f811/sources/witt-unit-cost-three-primary-comparison-hardness.md): available connectors, rather than a cost function or new coefficient primes, account for the gap. The result does not claim the same formula for non-squarefree order thresholds, arbitrary weights, or charts carrying three supports when more than three primes are active.
