# Packed orbit tomography: matching exponential scale and logarithmic query tradeoff

Start with the [single-cycle fixed-precision inverse](https://github.com/eliottcassidy2000/math/blob/af7b9f68a46e1d4e0b0670cd2b5a2f21ac93c6d8/05-knowledge/results/cyclotomic-unmarked-test-orbit-tomography-at-prime-precision.md). At prime precision p, a bank of N ports has an injective vector h(x) of responses to N designated test cycles, each of length at most pN. Here x is its original cycle-length partition. Every response subtracts the baseline dimension and the known internal test contribution. The original marks remain unobserved.

## One measured bank combines any nonnegative integer linear combination

For weights w_i ≥ 0, add w_i copies of the i-th test cycle as one registered auxiliary bank. Subtract the baseline and the dimension of the entire known auxiliary bank (including all its test–test cross terms). The result is exactly w·h(x). This follows from the ordered orbit-pair decomposition: original–original and test–test blocks cancel; every original–test block contributes once per copy and these blocks are independent direct summands. Consequently a bounded integer sensing matrix can be implemented physically, one row per augmentation.

## Upper bound

For any q≥1 there are q predetermined augmentations, each with at most pN² ceil(exp(7√N/q)) auxiliary ports, which recover every N-port inventory. Take L=ceil(exp(7√N/q)). Choose each coefficient of a q×N matrix independently and uniformly from {0,…,L−1}. For two distinct inventories, their response difference has some nonzero coordinate. Holding the other coefficients of any given row fixed, at most one choice in that coordinate can give a zero dot product. The chance of collision in all q rows is at most L^(−q).

For completeness, the partition count P(N) is at most exp(3√N). From the integer-partition product, for t>0,
```
log P(N) ≤ tN + Σ_{r≥1} 1/[r(exp(tr)−1)]
          ≤ tN + 2/t.
```
Here exp(tr)−1≥tr and Σ 1/r²<2. Set t=1/√N. A union bound over fewer than P(N)^2 pairs now leaves failure probability <exp(−√N); in particular a bank exists independently of the unknown inventory. Exhaustively enumerating partitions and checking packings makes the construction deterministic. One can also derandomize by conditional expectation: after any prefix of coefficients, the conditional expected collision count is computable by a finite scalar-sum convolution for each pair and each row; choose a value not increasing the expectation. Neither procedure claims polynomial preparation time. Once a packing is chosen, exact decoding by a response dictionary suffices.

## Lower bound

Even with adaptive choices, if q augmentations each have at most M auxiliary ports, there are at most (N²+1)(2NM+1)^q possible complete transcripts. The baseline dimension is bounded by N². For any chosen bank, each corrected response is a dimension of a subspace of the two cross matrix blocks, with total ambient dimension 2NM. Choices of probes are functions of the past transcript and do not add branching beyond those outcomes.

There are at least 2^(floor(√N)−1) inventories: take any subset of distinct lengths 2,…,floor(√N), plus enough fixed points to reach N. Thus
```
q log(2NM+1) ≥ (floor(√N)−1) log 2 − log(N²+1).
```

For fixed p and one augmentation, the auxiliary bank size is exp(Θ(√N)). More generally for fixed p, at most O(N^(2+δ)) added ports per augmentation for any fixed δ>0 is enough using Θ(√N/log N) augmentations, and no polynomial-size bank policy can beat that query order. The construction does not settle the optimal number of queries when each augmentation is capped at O(N) ports. It neither marks original ports nor changes precision.

The transport mechanism is entirely additive. The exponential single-bank cost comes from the number of distinguishable integer partitions, not from having to separate each test cycle by a different radix digit.

## A stronger lower bound for O(N)-size tests: untouched large primes

For fixed p and fixed C>0, if every augmentation has at most CN added ports, at least Ω_C(N/log²N) augmentations are necessary in the worst case, even adaptively. This closes most of the former linear-size gap: the upper bound is N, not merely an information-theoretic square-root comparison.

Take primes different from p in [N/4,N/2]. The prime number theorem gives Ω(N/log N) such primes. There are Ω(N²/log²N) unordered pairs of distinct such primes and O(N) possible pair sums. Pick a sum s with L=Ω(N/log²N) pairs. These pairs are vertex-disjoint as sets of primes, since the other member must be s−r. For every pair {r,s−r} use the inventory with those two tame cycles and N−s fixed ports. Their unaugmented hidden dimension is zero: all depths are zero.

For any allowed auxiliary bank, a corrected response can detect a prime coordinate r only if some positive-depth auxiliary cycle has tame part divisible by r. By the single-cycle formula, an unhit pair contributes exactly two, independently of which primes it contains, to each positive-depth test cycle; a tame test contributes zero. Thus every inventory whose prime pair has not been hit yields a common response to that whole bank. For sufficiently large N (with C fixed), an auxiliary cycle cannot be divisible by two of these primes because their product exceeds CN. Since each cycle that hits a prime has length at least N/4, an augmentation can hit at most floor(4C) of the disjoint pairs.

Follow the common-response branch. Every new test eliminates at most floor(4C) candidates from the unhit pool, regardless of adaptivity, so the algorithm needs Ω_C(L) tests. For caps C<1/4 there are no hits at all and reconstruction is impossible on this family. More generally, for N-sized large primes and M=o(N²), the same argument gives a lower bound of order N²/(M log²N) when M≥N/4. The bottleneck in this regime is that large prime labels cannot share a small test cycle, not the raw number of possible dimension values.
