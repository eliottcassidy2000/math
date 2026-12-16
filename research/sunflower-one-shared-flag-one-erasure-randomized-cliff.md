# One shared flag changes the exact randomized one-erasure cost

Add one physical core flag to the [disjoint randomized sunflower](https://github.com/eliottcassidy2000/math/blob/4f1fcbb6695119f997386693b12f4373eb83b46b/research/erasure-sunflower-randomized-expected-optimum.md). The center is all zero. Rival i is 1 on the core and its private petal i, and 0 on all other petals. The task is center versus any rival. There are m petals of q_i≥1 flags and at most one located erased reply. The input and its erasure are fixed before the private coins. Then the exact worst-input expected number of once-only reads is

| Number of petals | Exact zero-error expected cost |
|---|---:|
| 1 | 1 + 1/(q₁+1) |
| 2 | 2 + 1/(2(q₁+q₂)+1) |
| at least 3 | m |

The discontinuity at three is operational: the reader never has to touch the shared flag on a clean transcript, but when the one erasure is spent on a private flag the shared flag is guaranteed to answer all remaining alternatives at once. The deterministic worst-case cost for m≥2 is still m+1, consistent with the [erasure round cutoff](https://github.com/eliottcassidy2000/math/blob/29af630294acc6b065bf6874abc710459bc3450a/research/ramanujan-sunflower-shared-core-exact-sequential-round-threshold.md).

## Three or more petals

Privately order the petals uniformly and choose one uniform flag from each. Stop at any 1. If a private flag is erased, query the core immediately and use its live answer. If all private flags give 0, report center. For a fixed private erasure in petal i, on the center input the erasure is found with probability 1/q_i. Conditioned on finding it, the erased petal has a uniform position, and the expected query count is (m+3)/2. Otherwise the cost is m. When m≥3 this is never worse in expectation than m. Against an erased core, any zero-error reader on the center must obtain one 0 from every petal; this gives the matching lower bound. Nonzero inputs can only stop earlier on the same private random choices.

## Two petals

Set N=q₁+q₂. For the same private-first strategy, choose the last petal i with probability q_i/N. A private erasure costs an extra read only when it hits the selected flag of the last petal, with probability 1/N for every fixed erased flag. A core erasure costs exactly 2 on the center. Mix this strategy with a core-first strategy of probability 1/(2N+1). Core-first costs 3 on an erased core, and 1 against any private erasure. On a clean input the mixture costs no more than the displayed worst-case value. The two erasure cases balance at 2+1/(2N+1).

For the lower bound use only center inputs. Give the core erasure probability (N+1)/(2N+1) and distribute the remaining probability uniformly on the N private erasures. Look at a deterministic zero-error tree on the all-live zero path. If it asks the core before obtaining private zero reports from both petals, then on an erased core it needs at least three queries, and on every private-erasure input it needs at least one. Otherwise it costs at least two on every input in the distribution. In that second case, erase the particular flag that first supplies a zero from the second distinct petal along the all-live path: that erasure forces at least three queries. For any other erased flag, the first query is private and cannot alone settle all alternatives, so the cost remains at least two. The two cases of this distribution bound are equal to 2+1/(2N+1). It applies to any private mixture.

For m=1 the core and private flags are all interchangeable, so a uniform first flag and a second read only on its erasure attain the order-statistic lower bound from the disjoint result.

### Scope

These are expected read counts with one oblivious erasure, not worst-transcript depths or directional lie budgets. No assertion is made that the arithmetic reserve flag families realize this exact one-core incidence structure.
