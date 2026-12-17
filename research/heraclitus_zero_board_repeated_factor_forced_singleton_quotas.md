# Repeated prime factors add independent forced quotas to the proper-row zero board

Extend the [squarefree proper-row noisy bank](https://github.com/eliottcassidy2000/math/blob/ff86770152140f9d66974c048fd1823b5fa43d49/research/squarefree-zero-wedge-proper-row-sharp-bank-arbitrary-primes.md). Retain every nontrivial proper divisor row of n, and allow independently marked columns of threshold q: on r the bit is q|r. As in the source, fold physical column addresses by sign, so the capacity is c(q)=φ(q)/2 for q>2 and c(2)=1. A bank of distance d corrects any t wrong reports and s erasures with 2t+s<d. Completed marked rows are assumed; missing entries of a literal triangular wedge cannot be ignored.

Let n=∏pᵢ^eᵢ, with r≥2 distinct primes and n not a product of just two distinct primes. The only useful minimum-bank threshold types are
`pᵢ, pᵢ^k (2≤k≤eᵢ), pᵢpⱼ (i≠j).`
The exact rule is:
- **Each higher prime power pᵢ^k needs d distinct columns by itself.**
- After paying those quotas, the remaining optimum is the **same first-digit singleton/pair optimization** as on a squarefree modulus.
- Hence the additional cost is d·Σ(eᵢ−1), and the possible distances are precisely (1≤d≤\min(c(p₁)+c(p₂),\min_{i,k≥2}c(pᵢ^k))), with p₁,p₂ ordered by first-digit capacity; ignore the second minimum if there are no repeated factors.

For r≥3 the source's closed formula gives the first-digit cost unchanged. For r=2 with a repeated factor it is (d+\max(\lceil d/2\rceil,d−\min(c(p₁),c(p₂)))). Indeed if the singleton allocations are a,b, the pair allocation is d−min(a,b), so total cost is d+max(a,b), minimized under a+b≥d and the same capacities. The pair capacity is always at least the larger first capacity, from multiplicativity of φ after folding.

## Named witnesses and proof of sufficiency

1. Adjacent rows pᵢ^(k−1),pᵢ^k for k≥2 are both proper and nontrivial. Exactly one threshold distinguishes them, pᵢ^k, even if arbitrary composite columns are allowed. Since those constraints use no first-digit column, their costs add.
2. The two pure singleton rows pᵢ,pⱼ force aᵢ+aⱼ≥d. The adjacent rows pᵢ,pᵢpⱼ and the reversed choice force bᵢⱼ≥d−min(aᵢ,aⱼ). The compared product is proper by the stated hypotheses. These witness pairs see no added higher-digit types.
3. For arbitrary distinct rows compare exponent vectors. If any differing exponent reaches ≥2, take the corresponding higher threshold at the larger exponent; this single type already contributes d. Otherwise all differences are 0 versus 1. For incomparable rows, one singleton in each direction contributes at least d. For comparable rows, use a first-digit singleton j on a newly present prime together with pᵢpⱼ for a prime i already present in the smaller nontrivial row. Those two types contribute at least d. This proves the upper bound for every row pair and shows larger mixed thresholds cannot improve the minimum.

If n=pq with two distinct primes, the only proper nontrivial rows are the two singletons, so there is just the two-singleton constraint and the optimum is d when feasible. If n=p^e, the proper rows form a chain: the only forced thresholds are p^k for 2≤k≤e−1, at d copies each; a singleton or empty row set is trivial. At 42 the squarefree calculation permits distance two, whereas at 24 the single available p²=4 column is already an absolute obstruction to any erasure tolerance. At 18 the exact distance-two cost is five. Small exhaustive folded-column counts agree: for n=12,18,20,24,28,36,40, the distance-one minima are 3,3,3,4,3,4,4, and only 18 among these reaches distance two.

This exact separation of a forced higher-precision bill from the low mixed-prime problem does not reconstruct factoring from a compressed unmarked board, or extend to a global shtuka.

## Counting every optimal physical bank

The [concurrent general-modulus proof](https://github.com/eliottcassidy2000/math/blob/8df9805b62ff6143f7b16bbdd4cf23e8b88b5da7/research/zero-wedge-proper-row-general-modulus-prime-power-surcharge.md) independently gives the same cost and capacity cutoffs. Every optimum has exactly d choices at each higher power, no unnecessary thresholds, and tight pair quota bᵢⱼ=d−min(aᵢ,aⱼ). For every minimizing labelled first-digit allocation a, multiply C(c(pᵢ),aᵢ) over singletons, C(c(pᵢpⱼ),bᵢⱼ) over pairs, and C(c(pᵢ^k),d) over higher thresholds; then sum over all such allocations. This counts physical banks without identifying permutations of primes of equal capacity. A strict excess in a pair or higher-power quota would allow a deletion with unchanged distance, proving the converse classification.

- 18 at distance two: three optimal five-column banks, from choosing two of the three threshold-9 columns.
- 42 at distance two: 54 optimum six-column banks. The singleton counts must all be one (capacities 1,1,3), and one from each pair type gives factors 1,3,6. Total 1·1·3·1·3·6=54.
- 225 at distance three: 720 optimum eleven-column banks. The singleton counts are 1,2; choose two of four threshold-15 columns, all three threshold-9 columns, and three of ten threshold-25 columns: 6·1·120=720.
