# A deterministic gap at the exceptional convex overlap optimum

In [Hadamard's exceptional overlap flow](https://github.com/eliottcassidy2000/math/blob/1c11e127bbb8282b605fa3fa5057bb8eb61fe170/research/hadamard-gilbreath-long-overlap-flow-bound-strict.md), the whole-overlap lower bound is achieved in expectation for stride one, two shared bits, start 01 or 10, and discount q≥1/2. A deterministic tape pays at least

    [q(1−q)−1/8]/(1+q)

more in TV whenever 1/2≤q<(1+1/√2)/2. This does not address larger q.

Start at 01; complement covers 10. The time-one state is either 11 or 10. Its outgoing triple is one of 110,111,100,101. Each has uniform reference mass 1/8 and marked flux coefficient zero, because neither endpoint of these edges is 01 (except that 101 ends at 01). For the possible exception 101, its coefficient is −q, so it still has coefficient at most zero. The time-one triple necessarily has a positive deviation at least E=q(1−q)−1/8. In the marked flux inequality, the coefficient maximum is 1 and the coefficient minimum is −q. Spending positive deviation E on an edge with coefficient at most zero loses at least E from the putative gain (1+q)t at TV cost t. Thus t must be at least the exceptional convex minimum plus E/(1+q).

This proves a quantitative difference between the discounted flow relaxation and one physical tape. It does not say the lower bound is itself attained, and applies to deterministic binary tapes including the filtered prime representation.
