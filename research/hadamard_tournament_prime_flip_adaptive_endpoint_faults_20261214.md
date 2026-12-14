# Adaptive endpoint faults can beat the fixed prime-flip batch

In the [endpoint-fault atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d3dfbc4e3c0d11753341be58c3948fcad36426cb/abstract-concepts/tournament-shuffle-endpoint-fault-vertex-cover.md), a free prime flip reverses all its raw cross-arcs. Under up to s hidden wrong endpoints and e hidden erasing endpoints, with selective corruption at these vertices, a fixed batch has to have vertex-cover number at least 2s+e+1. **The fixed optimum need not be the adaptive one.** A prime flip on five singleton children with one wrong and one erasing endpoint requires exactly seven adaptive queries, versus ten fixed queries. Thus the distinction already occurs on a genuine five-vertex tournament.

A concrete carrier is the cyclic tournament on Z/5 with steps 1 and 2. It is prime: no module of size at least three can have an outside vertex, of out- and indegree two, uniform to it. Pairs of cyclic separations one and two are distinguished by vertices 3 and 1 for the pairs (0,1) and (0,2) respectively. A cyclic-triple deck does not distinguish the tournament from its converse. We take that free flip as the one unknown bit, with every other factor given.

## Three masks and no transcript tape

Normalize the reply on each arc against the first candidate, so the two truthful replies are 0 and 1. Maintain:
- A: the family of s-vertex sets covering every 1-reply arc, if the bit is 0;
- B: the family of s-vertex sets covering every 0-reply arc, if the bit is 1;
- C: the family of e-vertex sets covering every erased arc.

These families are exact: if a reply needs corruption it must touch a vertex in the appropriate set, and arbitrary selective corruption can then realize the entire transcript. We may pad budgets to exact size. The wrong-endpoint and erasing-endpoint allowances are independent, as in the fixed atlas. For an arc ab let F_d(ab) be the family of d-sets meeting {a,b}. The successors respectively restrict A, B, or C by intersection with F_s, F_s, or F_e. A successor with a new empty family is treated as finished: it either is impossible or leaves just one candidate. An arc with a feasible reply that leaves all three families unchanged cannot be the first useful query of an optimal worst-case strategy; on that branch the previous state recurs and the strategy could have skipped the query. Thus take one plus the minimum of the maximum successor depth over strictly progressing queries. All states decrease, and the optimal decision tree can be read off from the minimizing arcs. A previously read arc always has a feasible unchanged reply if both candidates remain, so no used-edge tape is needed.

For s=e=1 the masks are literally three subsets of the physical vertices. In a fixed batch the five-singleton query graph must have tau>=4, so its independent sets have size at most one: all ten arcs are necessary. Under adaptive querying the erasure mask and two separate wrong masks make that complete batch avoidable.

| Complete read carrier | Wrong endpoints | Erasing endpoints | Adaptive | Fixed |
|---:|---:|---:|---:|---:|
| 3 | 0 | 1 | 3 | 3 |
| 4 | 0 | 2 | 6 | 6 |
| 4 | 1 | 0 | 5 | 6 |
| 5 | 0 | 2 | 4 | 4 |
| 5 | 1 | 0 | 4 | 4 |
| 5 | 1 | 1 | **7** | **10** |
| 6 | 1 | 1 | 6 | 6 |
| 6 | 1 | 2 | 10 | 15 |
| 6 | 2 | 0 | 10 | 15 |

The four-site row is a graph-probe calculation, not a claim that four singleton children give a genuine prime tournament. [Exact minimax replay](https://github.com/eliottcassidy2000/math/blob/0e3c79e275809266cae5c50b03f8362b131061fb/research/hadamard_tournament_prime_flip_adaptive_endpoint_faults_20261214.cjs). The five-site mixed game uses 1,711 nonterminal memoized states, up to interchange of the two wrong masks. Its exact recurrence proves the lower bound of seven as well as supplying a seven-query strategy.

A universal check: before 2s+e+1 queries, an adversary can answer e times with erasure, then s times with 0 and s times with 1. Each group can be explained by one endpoint per query and admits both worlds. So whenever the carrier has a matching of size 2s+e+1, the fixed and adaptive optima coincide and equal that bound. The gains above occur where disagreement support has to reuse physical endpoints.
