# Adaptive hinge fault budgets and a separation-blind phase bank

Use the [named-phase finite observer](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md). Compare one prescribed affine transcript against honest replies from a common input. Both hypotheses allow at most e corrupt replies and s marked erasures; repeating a form is allowed.

## Exact adaptive reduction for any one-reference observer

Let N(D) be the shortest fixed list at Hamming distance at least D from every competing honest list. Then the adaptive optimum is
```
                        N(e+1)+e+s.
```
For the upper bound, take a fixed N(e+1)-list. Repeat each pending read on an erasure or on a reply that disagrees with its reference value. Advance only on agreement. The (e+1)-st nonreference reply rejects; completion accepts, because the agreeing sublist alone contains at least e+1 mismatches for every coherent competitor. With no more than s erasures, success costs at most N(e+1)+e+s, and on rejection at most N(e+1)−1 advances have occurred.

For the lower bound erase the first s replies, then follow the exact reference path for N(e+1)−1 further queries. A coherent competitor still fits that sublist with at most e lies by optimality of the fixed length. For e more reads give its own truthful replies. The reference is still possible (at most e late corrupt replies), and the competitor is still possible (at most e early ones). Thus no earlier stop is sound. This argument permits arbitrary legal covectors within a named phase, and avoids having to search adaptive trees. It is the one-reference problem, not recovery of all coherent inputs.

For a **named** separation, N(D)=2D+(D mod 2), hence the adaptive optimum is `3e+s+2+((e+1) mod 2)`. One wrong reply costs **five** adaptive reads rather than seven fixed; two cost nine rather than eleven. With only erasures the cost is s+3. These bounds do not assert that distinct fresh covectors always suffice.

## A fixed phase allocation common to all separation types

Keep the allocation of phase labels fixed but allow the transverse covector and reference normalization in a given label to use its known separation type. This is not a fully unnamed coefficient bank. The feasible centers are 0,2,3,4, so the required load conditions on opposite pairs run over the edges of K5 except {0,2} and {3,4} (those would have center 1). These inequalities suffice: a coherent point fits at most a pair of phases, unless it fits one of the two true triples. A true triple misses a required edge; a pair misses three phases, among which at least one edge is required because the omitted edges are disjoint. Use one transverse equation in each counted phase. Each edge inequality is necessary because a point at the opposite triple fits all other phases, even with full covectors.

The exact fixed optimum is `ceil(5D/2)`: the required graph contains the cycle (0,1,3,2,4,0), whose five inequalities give the lower bound. For even D use equal weights; for odd D use floor(D/2) at the two ends of one omitted edge and ceil(D/2) at all other vertices. In the same normalized one-reference model a phase policy independent of separation can therefore use exactly `ceil(5(e+1)/2)+e+s` adaptive reads, with the same repeat-and-advance rule. In the lower bound its reference-only prefix is independent of separation, so a bad separation and a coherent competitor for that prefix can be chosen together. If even the reference offsets or allowable covectors are not known by type, that is a different problem.
