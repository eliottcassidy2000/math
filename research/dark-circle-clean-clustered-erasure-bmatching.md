# The clean-erasure cost is an endpoint b-matching

Fix t≥2 and 1≤e<t in the high-girth degree-(t+1) regular first bank, of sufficiently large admissible order. Assume all surviving answers agree with a base word; all e known erasures are spent in the bank. Euler's [separated erasure law](https://github.com/eliottcassidy2000/math/blob/46ed17ddfb9fef6b82235c594689e4f17c10b5a8/research/dark-circle-two-batch-clean-separated-erasures-exact.md) extends to arbitrary placement as follows.

Let V be the set of erased-edge endpoints, m=|V|, a_v their erased degrees, and B the graph of *unused* pairs within V, the complement of the original bank induced there. Give v capacity d_v=t+a_v. Then the exact simultaneous finishing cost is
```
C = mt+2e − ν_d(B),
```
where ν_d is the maximum number of edges of B selected without exceeding any d_v (each edge once). This is not the worst-case theorem for transcripts containing bank lies.

The original boundary of a plausible flip has size at most t+e<2t, so the smaller shore is a forest. Every nonsingleton original forest shore has boundary at least 2t, and a clean vertex costs t+1. Thus the only alternatives are single erased-endpoint flips, with residual lies a_v−1. Comparing one with the base requires at least t+a_v fresh incidences. Those degree demands suffice for every other pair of candidates too: singleton flips at u and v have distance at least d_u+d_v−2, strictly exceeding (a_u−1)+(a_v−1). To optimize, count internal queries as serving two demands and exterior queries as serving one, discarding reads that serve no demand. In any minimum batch, if some internal degree exceeds d_v, replace an incident internal query by a new external query at its other endpoint (using a common unaffected reference). It does not reduce any required coverage and eliminates one surplus incidence; iterate. With capacities respected, the displayed bound follows, and it is attained by a maximum capacitated matching plus fresh exterior reads.

## Exact maximum over clean placements near the sparse regime

If t≥2e−3 (still with e<t), all available internal edges can be used: each vertex has at most 2e−2 unused internal neighbors against at least t+1 required incidences. The formula becomes
```
C = mt+2e − binom(m,2) + |E(G[V])|.
```
Take girth greater than 2e, so |E(G[V])|≤m−1. The increment in the resulting upper bound f(m) between m−1 and m is t−m+2. For t≥2e−2 a maximum is at m=2e. A bank path on 2e vertices is induced by girth; erasing its alternating edges attains the maximum, with exactly e−1 *live* internal bank edges in addition to the erased matching. Consequently the maximum is
```
2e(t+1) − binom(2e,2) + 2e−1,
```
exactly e−1 worse than the separated case (in this range). When t=2e−3 and e≥4 the maximum is one larger than this expression: f(2e−1)=f(2e−2)=f(2e)+1. On a path of 2e−1 vertices erase edges 1,2,4,…,2e−2, numbering edges from one. It attains f(2e−1). Thus this one-step transition genuinely prefers an erased pair with a *shared* endpoint to erasing a matching, even though the latter has more marked endpoints.

## Source connections

- [Staircase/chord seam](https://github.com/eliottcassidy2000/abstract-structures/blob/6e5772a/concepts/cross-fold-seams/chord-endpoint-ballot-transfer.md): count the actual shared boundary before substituting a universal bound. Here |E(G[V])| is the count that must stay marked.
- [Sheet-deck Kirchhoff battery](../04-computation/lrc14_deck_kirchhoff_rigidity_opus_S300.py) separates the conserved total from stratum-level fluctuations. Here 2e is conserved, but the demand mt and unavailable-pair count depend on actual placement.
- [Zeckendorf/Ferrers double carry](../05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) measures fibre loss by a two-row strip instead of its coarse color. Here endpoint erased degrees and the internal graph likewise cannot be replaced by just e below the sparse threshold.
- [Rank-two Stepanov comparator](../05-knowledge/results/stepanov_rank_two_commutator_exact_discriminant_budget_20261210.md) uses the same marked frame for multiplicity and cost. The shared-frame requirement here is that the tested pair be fresh in the very bank that caused the remaining lie budget; an already-read edge cannot create a discount.
