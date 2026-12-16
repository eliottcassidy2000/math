# Why subtracting one from a shore sum does not close the unequal-shore carry game

For the [edge-query lie game](https://github.com/eliottcassidy2000/math/blob/5ee4d81e2f172cf0b643bcf3fd85c0cd9334d133/research/moore57-punctured-carry-all-error-adaptive-strategy.md) on K(m,n) minus a matching, with m>n≥3 and uniform initial capacity c=e+1, the known bracket is mc−1 to mc. Let L,R be the remaining sums of candidate capacities and H the sum of the three largest individual capacities.

The tempting asymmetric potential max(L−1,R,H−1) fails to drop in both branches at certain states. In particular, take three left candidates and two right candidates tied at capacity a≥1, with every other capacity zero. The potential is 3a−1. Any no reply leaves at least three of those five candidates unchanged. Hence H−1 cannot drop. Moreover a no reply to an edge hitting two candidates leaves three at capacity a; the adversary for three candidates then forces 3a−1 further reads. This is an actual counterexample to the proposed bound for arbitrary capacities, even in the complete bipartite query graph.

This state does not settle the initial unequal-shore question: a strategy might avoid reaching it at the wrong budget. One must control the five-way tie or use a potential that assigns it an extra unit, rather than subtracting a unit solely based on the larger shore.

## The exact no-error boundary

For e=0 and m>n≥3 the value is m when m=n+1, and m−1 when m≥n+2. In the first case, after m−2 zero answers at least three vertices remain, since each question deletes at most two, and one more binary query cannot decide among them; the general upper bound m therefore wins.

For m≥n+2, choose n disjoint permitted edges matching the smaller shore into the larger (a deleted matching cannot obstruct this; Hall's condition holds since any two left vertices together reach the entire larger shore). Query their membership in succession. At the first yes, two candidates remain, and a query distinguishing them costs one more, so at most n+1≤m−1. After n zeros only m−n larger-shore vertices remain, each testable individually using an incident edge to an eliminated smaller-shore vertex. Exactly m−n−1 more questions suffice. The all-zero lower bound on the larger shore gives m−1. This distinguishes the one-vertex imbalance from larger imbalances in the no-error regime, without relying on the failed potential above.

## Full lie-budget resolution

The [matching-sweep proof](https://github.com/eliottcassidy2000/math/blob/e74e21d007a8124bb181d4e9bbbe4ba9c535f3b4/research/moore57-unequal-shore-adaptive-carry-exact-all-errors.md) settles the outstanding case for every e: the value is m(e+1)−1 except at e=0, m=n+1. It avoids the arbitrary-state tie by spending one extra smaller-shore strike on the planned all-zero branch before switching to the symmetric potential.
