# Repeated prime factors add a forced surcharge to noisy zero-wedge diagnosis

The [squarefree proper-row theorem](https://github.com/eliottcassidy2000/math/blob/ff86770152140f9d66974c048fd1823b5fa43d49/research/squarefree-zero-wedge-proper-row-sharp-bank-arbitrary-primes.md) minimizes the number of folded multiplication columns that identify a nontrivial proper divisor row at a prescribed Hamming distance. Here the same calculation works for **every possible modulus**. When there are at least three prime factors, solve exactly the same squarefree problem, and add d columns of each higher prime-power threshold. Each such type also imposes a physical capacity cutoff.

## General criterion

Write n=∏p_i^(a_i). The threshold of a named folded column indexed by x is n/gcd(x,n), and its bit on row g is 1 iff the threshold divides g. For threshold e>2 there are φ(e)/2 physical columns, and for e=2 there is one.

Keep every divisor row except 1 and n. A distance-d bank is characterized by:
- If n has at least two distinct prime factors, every pair of distinct prime singleton thresholds has total count at least d.
- For every i≠j such that p_i p_j is a proper divisor of n, count(p_i p_j)+min(count(p_i),count(p_j))≥d.
- Each higher prime power p_i^k, k≥2, which is a proper divisor, has count at least d.

Necessity follows from the named row pairs p_i vs p_j, p_i vs p_i p_j, and p_i^(k−1) vs p_i^k. In the last pair **only the column type p_i^k differs**. Conversely, if two rows differ in a coordinate at a valuation threshold k≥2, that type alone gives distance d. If not, they differ only in presence of primes at exponent one. Incomparable rows then exhibit one distinct prime on each side. Comparable rows differ by one or more new primes; choose one and pair it with any already retained factor of the smaller nonunit row. The corresponding singleton and pair columns give distance d. No other threshold type helps any lower bound or is required by the construction.

## Exact price and edge cases

If n has ≥3 prime factors, let T be the set of all higher prime powers dividing n. The exact minimum is the squarefree optimum plus d|T|, provided all the extra types have capacity at least d. Their quotas are independent, so any impossible capacity is a certificate that even the full physical bank fails.

If n has precisely two distinct prime factors and is not squarefree, p_1p_2 is proper. Write s₁≤s₂ for their singleton capacities. The singleton/pair part costs d+max(ceil(d/2),d−s₁), feasible iff d≤s₁+s₂. Indeed take the two singleton counts with the least achievable maximum, and take the tight pair count d−min(a₁,a₂). Add d for every higher type as above. For squarefree n=pq only the two prime rows remain, so the answer is d provided d≤s₁+s₂.

For n=p^a, a≥3, only the higher types p²,…,p^(a−1) are required, for cost (a−2)d and capacity cutoff at p². For a≤2 there is at most one observed row, so a bank with zero reads suffices. The budget corrects t wrong reads and s erasures exactly when distance exceeds 2t+s.

Example from the 1–42 atlas: n=36=2²3² has two extra thresholds 4 and 9. Although the singleton/pair chart would permit distance two, there is only one folded column of threshold 4. One erased column therefore cannot be tolerated. In contrast, removing the unit row at n=42 did make one erasure possible. At n=225=3²5² there is no such bottleneck at distance three: the prime part costs five, the two higher types cost six, and the exact total for one wrong bit is eleven.

This is the longer valuation-chain version of the [first-42 proper-row wedge](https://github.com/eliottcassidy2000/math/blob/0ce81e1112992e3e5e84453e49932f31c1aee562/research/first-42-multiplication-wedge-sharp-partial-divisor-order.md). The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) similarly separates a shared rank from its prime-power stages. The [Fano–heptagon erasure obstruction](https://github.com/eliottcassidy2000/math/blob/e0db18b21b4293db86e3eea1a4c86a69b6d22e86/research/fano-heptagon-four-charts-sharp-erasure-recovery.md) is an incidence analogue of the compulsory threshold pair, not an arithmetic equivalence. No succinct factorization or Gilbreath-wall implication follows.
