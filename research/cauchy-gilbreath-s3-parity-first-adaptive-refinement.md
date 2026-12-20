# The exact cost of adaptive refinements in the three-color palette ring

[Lagrange's one-bit result](https://github.com/eliottcassidy2000/math/blob/136f60116fd73b9b227f1336d041410407e9aad5/research/lagrange-gilbreath-palette-carousel-common-quotient.md#optimal-one-bit-read-parity-is-exactly-best) gives distance 1/2 for parity and 1/2+2m/6^m for all m three-valued counts. There is an exact intermediate cost law if we first read each site's parity and then adaptively refine individual even sites to distinguish identity from a 3-cycle. This is a result about **that staged query model** with expected cost, not arbitrary protocols that omit or interleave the first parity bank.

Let P0 be independent returns and P the ring law. Only the all-even branch needs further work. Given that branch under P0, use a=1/3 for identity and 1−a=2/3 for a 3-cycle. To recover j of the m equal-mass exceptions, the smallest conditional expected number of extra reads, for 1<=j<=m, is

    C_j = (1 + a^(m−j) − 2a^m)/(1−a) − j a^(m−1);   C_0=0.

The achievable distance at that cost is 1/2+2j/6^m. Under P0 the unconditional extra cost is 2^(−m) C_j; under P it is 2^(1−m) C_j. With seeded randomization the optimal frontier is the lower convex envelope of the cost/gain points (keep the seed in the reported transcript).

## Why a complete exceptional word is the only gain

For a parity vector with some odd entries, the full likelihood ratio is already 0 or 2; no refinement can change the best decision. For the all-even vector the ratio on a completed word with k three-cycles is 2+4(−1/2)^k. Its only negative decision relative to 1 is at k=1 (ratio zero). On any partial word with at least one unread site the ratio is exactly 2: the conditional mean of the standard character on an even unread site is zero. Thus no partial leaf can expose an exceptional negative contribution. Each fully read one-three-cycle word contributes exactly its null mass 2/6^m to the distance improvement. All other new leaves leave the parity decision unchanged. The possible captured exceptional words of any fixed deterministic tree identify a target subset J of sites.

## Optimal decision tree for a target subset

Follow the all-identity spine until its last queried coordinate, at depth L. Before a query at depth i, this spine is reached with probability a^(i−1) under the all-even null. At a target site queried at depth i, a 3-cycle sends the tree into a subsidiary branch. To capture the exceptional word in that branch, every other unread site must be certified identity; stop on the first further 3-cycle. Its conditional expected cost is (1−a^(m−i))/(1−a), so its contribution including probability of arrival is a^(i−1)−a^(m−1). When a nontarget site is a 3-cycle the tree can stop immediately. This gives the sharp lower bound for a given spine and is achieved by that very construction.

For a fixed L the j target sites should occupy the last j spine positions because a^(i−1) decreases with i. The cost is then [1+a^(L−j)(1−2a^j)]/(1−a)−j a^(m−1). It decreases with L since a=1/3 and j>=1. Hence L=m: **query all nontarget sites first**, then query target sites until the decision is forced. This proves the exact C_j. Under the ring conditional on all even, any proper subfamily is still independent uniform in A3; every decision to incur the next read uses fewer than m sites. Thus the conditional expected costs under the two laws are identical. The all-even branch itself is twice as likely under P.

For j=m the policy simply stops at the second 3-cycle or the end. It recovers *all* of the full-count gain with conditional expected extra cost 3−3(m+1)/3^m. The unconditional cost is asymptotically 3·2^(−m) under the null and 6·2^(−m) under the ring, even though the worst-case extra cost is m. An independent dynamic program checked the closed form for every j at lengths 1 through 14.

## Three archive tests

- [Collatz first-hit budgets](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) keep a named stopping time rather than charge every path for its ultimate length.
- [Mondrian outer checks](https://github.com/eliottcassidy2000/math/commit/0ff151575fd535e0ea363eeec10c9364fb383af5) isolate exceptional readout strata where one ordinary parity bank misses a distinction.
- [Sudoku no-reread policies](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) distinguish an adaptive decision tree from fixed extra reports. Here each site is refined at most once.

Neither the staged cost formula nor the random-label model controls actual prime adjacency.
