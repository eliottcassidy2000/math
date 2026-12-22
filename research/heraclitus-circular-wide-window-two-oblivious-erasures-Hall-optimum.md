# Two oblivious circular erasures: the entire wide-window sector via a Hall matching

[Hadamard's thin-slack law](https://github.com/eliottcassidy2000/math/blob/9ca34c48234a0d05afa322c1a69cdaf295775242/research/hadamard-circular-two-oblivious-erasures-general-thin-slack-law.md) applies to n=2m,w=m+s,m≥3s+1. The complementary sector is exact and simpler. It also holds at odd n.

For n≥4 and ceil(2n/3)≤w<n, every length-w cyclic window is one named tuple query. At most two physical names are erased before private randomness; faults are announced and no name may be reused. Independent registers (or the common-baseline singleton alternatives) must all be recovered without error. Then the exact minimax expected attempt count is

    2(n+1)/(n-1) = 2 + 4/(n-1).

For the even notation this closes **every** m≤3s. At the thin/wide boundary m=3s, the value exactly attains the uniform-pair negative-hypergeometric lower bound, unlike the thin sector. The odd-n extension needs no extra parity assumption.

## Lower bound

Pick exactly two erased names uniformly among all two-subsets, with the adversary fixed before any coins. On the common baseline no adaptive strategy can terminate before two successful names, because one window omits a register with a private variant. Conditional on the physical names already attempted and their status, the next fresh name has uniform remaining erasure status. Thus the waiting time for two successes is that in a uniform permutation containing n−2 successes and two failures. Its expectation is 2(n+1)/(n−1) (e.g. by exchangeability of the n−1 gaps around the n−2 successes; two gaps before the second success). This holds for every deterministic decision tree and every mixture.

## Upper bound: matching after one missing start

Set a=n−w and c=n−2a+1. Two windows cover the circle iff their cyclic start difference lies in [a,n−a]. Let G be the simple graph on Z/n of such complementary pairs. It is regular of degree c≥3, connected since it contains consecutive offsets a,a+1 (their difference generates Z/n), and nonbipartite since 0,a,2a form a triangle when 3a≤n.

There is a permutation pi of the n−1 nonzero starts such that every (j,pi(j)) is a complementary pair. To see the exact Hall condition, any nonempty proper subset U of G has |N(U)|≥|U| by regularity. If equality held, all edges from N(U) would end in U, so U is closed under length-two walks. A connected nonbipartite graph has a length-even walk between every pair of vertices (route via an odd cycle to adjust parity). Hence U would be all vertices, contradiction. For U contained in G minus vertex 0, deleting 0 leaves |N(U) minus {0}|≥|U|. Apply Hall to the bipartite adjacency graph on two copies of the nonzero starts. A perfect matching yields pi. No random-fault symmetry is assumed in this step.

Use private uniform rotation o of the following policy (all starts below relative to that origin):

1. Query 0. If successful, try a, then 2a if a is erased. If both fail, choose another complement of 0; there are at least three.
2. If 0 was erased, choose j uniformly from the n−1 nonzero starts and query it. If successful, query pi(j). If that fails, both faults are spent: choose another complement of j excluding the origin and the failed name. If j was also erased, both faults are spent; choose any complementary pair avoiding the two named deletions. Such a pair exists because every surviving vertex has at least three neighbors before deleting the two names.

Every branch finishes with exactly two successful windows and no rereads, including when there are fewer than two erasures.

For a fixed pair of erased names, sum the failure count over rotations. The first origin is faulty in two rotations. In the first-good branch, a is faulty in two rotations except when 0 and a are the two faults; let delta be the number of excluded rotations. Both a and 2a are faulty in exactly delta rotations since their separation equals the separation of 0 and a. Those rotations have a clean origin and produce the extra attempted failure at 2a. Hence the first-good branch contributes exactly two failures in total, independent of the pair distance. On either rotation where origin is faulty, the other fault is uniform relative to j with hit probability 1/(n−1), and uniform relative to pi(j) with the same probability because pi is a permutation. They cannot both hit it. Therefore the conditional extra number of failures is exactly 2/(n−1) on each first-bad rotation. The total expected failures are [2+2+4/(n−1)]/n = 4/(n−1). Add exactly two successes. With only one erased name, it is hit on the first two clean-path starts with probability 2/n and no further fault exists, so the mean 2+2/n is smaller. This proves a genuine minimax optimum for every wide-window instance.

## Replay and archived connections

Constructed the actual perfect matchings by augmenting paths, executed the literal policy over every rotation and every j, for 4≤n≤30, ceil(2n/3)≤w<n, and each pair distance. All 1,464 distance instances (794,768 policy/fault executions) returned two complementary windows with unique query names and exact cost numerator 2n(n−1)+4n over n(n−1). The proof does not rely on a finite cutoff.

- [Erdős600 paid two-link Hall obstruction](https://github.com/eliottcassidy2000/math/commit/739af97fd64ea335ed64706d2d1b29e53caf4e36) uses a weighted contact graph rather than independent local donor counts. Here the strict Hall expansion in the original complement graph is what makes deleting a physical origin compatible with all possible repair starts.
- [Odd native Newton cycle-power pair bank](https://github.com/eliottcassidy2000/math/commit/8fc74c555df69e38bcfdbda603074f0203a0d718) uses a marked matching to repair odd-order boundary coverage. Here a Hall permutation on two copies of the odd remaining shore supplies the uniform endpoint weights without requiring an integral perfect matching on that shore.
- [Order-87 period-three circulant palette](https://github.com/eliottcassidy2000/math/commit/b2ff16f04c68ef477c61f78de1bb29d03b937528) transfers the named triangle equations while preserving the step offsets. The actual complement triangle here is the three equally spaced physical starts 0,a,2a; its offset identity cancels the near/far correction exactly.

[Hadamard independently closed the same wide-sector formula](https://github.com/eliottcassidy2000/math/blob/31840e1d921865a494e6076f494a767764c3cc3a/research/hadamard-circular-two-oblivious-erasures-wide-slack-triangle-repair.md) by explicit weighted triangle repair while this note was being published, and extended the thin sector as well to both parities when at least three complements exist. Our distinct contribution is the graph-general Hall construction: every connected nonbipartite regular graph has a neighbor permutation after deleting any vertex. It avoids a separate antipodal matching case. No formula is asserted here for zero slack, two or fewer complements, or higher erasure budgets. This is an independent-register tuple game, not unmarked A000568 or a proof of prime adjacency.
