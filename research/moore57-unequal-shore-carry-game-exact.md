# Why subtracting one from a shore sum does not close the unequal-shore carry game

For the [edge-query lie game](https://github.com/eliottcassidy2000/math/blob/5ee4d81e2f172cf0b643bcf3fd85c0cd9334d133/research/moore57-punctured-carry-all-error-adaptive-strategy.md) on K(m,n) minus a matching, with m>n≥3 and uniform initial capacity c=e+1, the known bracket is mc−1 to mc. Let L,R be the remaining sums of candidate capacities and H the sum of the three largest individual capacities.

The tempting asymmetric potential max(L−1,R,H−1) fails to drop in both branches at certain states. In particular, take three left candidates and two right candidates tied at capacity a≥1, with every other capacity zero. The potential is 3a−1. Any no reply leaves at least three of those five candidates unchanged. Hence H−1 cannot drop. Moreover a no reply to an edge hitting two candidates leaves three at capacity a; the adversary for three candidates then forces 3a−1 further reads. This is an actual counterexample to the proposed bound for arbitrary capacities, even in the complete bipartite query graph.

This state does not settle the initial unequal-shore question: a strategy might avoid reaching it at the wrong budget. One must control the five-way tie or use a potential that assigns it an extra unit, rather than subtracting a unit solely based on the larger shore.
