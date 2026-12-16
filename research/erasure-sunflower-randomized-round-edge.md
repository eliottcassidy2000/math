# The last randomized feedback round has an exact price

Use the [private-randomness, erasure-only sunflower](https://github.com/eliottcassidy2000/math/blob/4f1fcbb6695119f997386693b12f4373eb83b46b/research/erasure-sunflower-randomized-expected-optimum.md). Here all m petals have exactly q physical flags and 2≤e<q. A batch may be chosen from earlier answers, but all queries in it are charged before any answers arrive.

With e+1 batches the exact worst-input expected cost is m+e/(q−e+1). With only e batches it is exactly
`m + e/(q−e+1) + (q−e)/binom(q,e)`.
Thus no strategy with at most e batches attains the unconstrained expected optimum.

## Upper certificate

Randomly order each petal. Parallelize one query per unresolved petal in each of the first e−1 batches, then query two in every still-unresolved petal. Stop at any 1. It suffices to price the all-zero state for the same erasure set, since early detection of a 1 only helps.

A petal with s erasures contributes its ordinary expected surplus f(s)=s/(q−s+1), plus possible wasted last-batch queries. There is no waste if s≤e−2. At s=e−1 the waste expectation is 1/binom(q,e−1), the probability the first e−1 queries were exactly the erasures. At s=e the waste expectation is (q−e)/binom(q,e): the probability the first e−1 queries are erased and the next would have been live. The sum of ordinary surpluses is at most f(e). When e≥3, at most one petal can have s≥e−1. Its waste is at most (q−e)/binom(q,e), since (q−e+1)/e≤q−e. When e=2 the only additional case is two petals with one erasure in each, where the combined surplus is 4/q, exactly f(2)+(q−2)/binom(q,2). This proves the worst-input upper bound.

## Lower certificate

Choose the all-zero state and erase a uniformly random e-subset of one fixed petal. In any deterministic zero-error e-batch reader, follow the hypothetical branch in which every queried flag in this petal is erased. Before or at the eth batch there must be a first batch querying at least two flags there: otherwise there is an actual e-erasure set erasing every query to the petal, leaving the corresponding rival indistinguishable. Before the first such multiple query, let k≤e−1 be the number of flags queried in the petal, all of them erased on this branch. Order the flags in the first multiple batch by a fixed tie rule. If the first one is live, at least one other read in the batch is wasted. The probability of the prefix and this live read is
`binom(q−k−1,e−k)/binom(q,e) ≥ (q−e)/binom(q,e)`.
For a clean lower-bound accounting, internally order all queried flags within each batch. The expected position of the first live flag in the chosen petal is still (q+1)/(q−e+1), by conditional uniformity without replacement; batch reads after the first live flag are in addition. Each other petal costs at least one. The same bound holds for mixtures of readers, proving sharpness.

At e=1 a single batch must contain at least two flags in every petal (2m cost), whereas two batches reach m+1/q. The result compares expected-cost private randomness against an oblivious erasure pattern, not the deterministic batch surcharge or a CRT prime-packet construction.

Archive interfaces: [the deterministic balanced first-batch recurrence](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md), [choice of owner versus reconstructing a full flag report](https://github.com/eliottcassidy2000/math/blob/588171c7dd1d3f749d913f9e359fc7a66e469f3e/research/gilbreath-shift-fifteen-randomized-six-flag-reader.md), and [physical read availability on a rooted tower](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/opposite-port-regular-tower-recovery.md) separate three different sources of read cost.
