# All fault budgets for the exact 288- and 282-gap raw wheel fibers

The [clean named-wheel bounds](https://github.com/eliottcassidy2000/math/blob/48e33a22240be7a461c10f9ba2c1b53456f2ac75/research/gilbreath_minimum_named_wheel_exact_fiber_288_and_282.md) price recognition of the exact raw lift family, not merely the folded guard. In the same 288/mod-68 and 282/mod-52 charts, choose a fixed bank of slot-prime divisibility checks, with repeated tests counted. Let D be the desired Hamming distance from all passing clips to all full-wheel-invalid lifts. For e wrong test replies and z erasures set D=2e+z+1.

| Fixture | Exact minimum for every D≥1 | Number of minimum unordered banks |
|---|---:|---:|
| 288, 3/5/7 | 31D | (D+1)^7 binom(D+2,2) |
| 282, 3/5 | 45D | (D+1)^9 |

Thus for one error without erasures the prices are 93 and 135. If checks must be distinct, **even one erasure is impossible** for exact recovery in both charts.

## Disjoint witnesses that also cover

For each fixture the [standalone replay](https://github.com/eliottcassidy2000/math/blob/6b535d3600eab36a877f11460d9ebbd6de6eccca/research/replays/gilbreath_wheel_disjoint_fault_banks_288_282.js) certifies a disjoint family of groups of elementary tests. All tests within a group are at one slot, although a slot can host several disjoint groups.

1. Each group is the *entire* violation set of an increasing lift; all other wheel checks on that lift pass. To verify such a witness, process the nondecreasing quotient register greedily, requiring exactly that divisibility mask at the marked slot and zero mask elsewhere. This succeeds for every supplied group.
2. Every full-wheel-invalid lift contains at least one whole group in its violation set. To verify it, reject a candidate at any slot just when its mask contains a whole group there. Keep the least quotient of any still-reachable bad prefix, using the one-state dominance rule from the clean note. No bad path survives.

Every genuine lift has the all-pass response vector. So a bank at distance D must spend at least D queries among the tests of each group by (1); by (2), that condition also suffices. Disjointness forces the stated linear cost and says that every optimum distributes exactly D repetitions among the tests of each group, with no extras elsewhere. At 288 there are 23 singletons, seven two-test groups, and one three-test group. At 282, across both anchored sectors, there are 36 singletons and nine two-test groups. Stars and bars gives the formulas for every integer D; no bounded-budget enumeration is needed. Singleton witness groups also prove the fresh-bank impossibility.

This is a decision certificate for exact raw-fiber membership under a noisy fixed bank. It is not a lower bound for accepting a larger family which nevertheless passes the folded guard, and it does not presume independent faults at different arithmetic primes.
