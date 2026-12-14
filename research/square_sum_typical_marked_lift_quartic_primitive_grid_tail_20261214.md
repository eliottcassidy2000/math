# Typical marked square-sum lifts have quartic height without a log loss

Fix a positive odd squarefree center C. At dyadically adequate matrix precision N, let H_min(σ) be the first positive, distinct-root conflict height carrying the fully admissible mark σ. Sample uniformly among admissible marks, or from any congruence orbit of one of the bounded seed matrices used in the [positive-cone lift](https://github.com/eliottcassidy2000/math/blob/a14829c61533d0ab328fe028e8e7b346938463c9/research/square_sum_marked_conflict_height_four_positive_conjugator_20261214.md). Then for every sufficiently large integer T,
```
limsup_(N→∞) Pr[ H_min(σ) > K_C N⁴ T² ] ≤ exp(−c T² log T).
```
Here T is fixed before the limsup, c is absolute and K_C depends on the fixed center. Thus every fixed quantile of H_min is O_C(N⁴), with its own quantile constant. This does not remove the logarithmic loss in Liouville's [worst-case bound](https://github.com/eliottcassidy2000/math/blob/26b7d70aaa8d50a895d1cc400a07688155d7802a/research/square_sum_marked_conflict_two_coordinate_sieve_log_lift_20261214.md), and does not cover moving T without an additional quantitative argument.

## 1. Average the obstruction to a primitive lift

Start with a uniform residue column (a₀,c₀) in [0,N)², not yet conditioned to be primitive modulo N. Use Liouville's cone box
```
a_i=a₀−(19T+i)N,     c_j=c₀+(5T+j)N,    0≤i,j<T.
```
When conditioned on primitivity, primes dividing N cannot spoil a cell. For p≤T and p∤N at most (T/p+1)² cells are divisible by p simultaneously. Their total is at most (π²/6−1)T²+O(T log(2T)). For large T, failure to find a primitive lift therefore requires at least k=floor(T²/4) cells to be charged by primes p>T with p∤N. Each of those primes can charge **at most one** cell, since each coordinate's offset interval has length T. This turns the tail into an unusually large number of distinct prime hits, not just a bound on the expected number of spoiled columns.

First truncate the prime tests to T<p≤R, with R fixed while N grows. Modulo each eligible p, the two column residues are asymptotically uniform, and CRT makes these finite prime tests independent. More precisely the product modulus of all primes up to R is fixed, so total variation from uniformity tends to zero, uniformly over which primes divide N. For an eligible p>T the chance that it hits some cell is exactly T²/p² in that uniform model. The total mean is at most T²∑_(n>T)n^(−2)≤T. Independence and the factorial-moment bound then give
```
Pr[at least k distinct prime hits in (T,R]] ≤ T^k/k! ≤ exp(−c₀ T² log T).
```

For fixed T,R the discarded large primes are harmless even before conditioning. Both coordinates have magnitude O(NT) and are nonzero. For any fixed cell (i,j) and p∤N, the probability of simultaneous divisibility is at most (1/p+1/N)² under the original uniform pair. Thus
```
Pr[some prime p>R hits any cell]
  ≪ T² ∑_(R<p≤O(NT)) (1/p+1/N)²
  ≪ T² (1/R + log(2NT)/N + T/N).
```
Pass to limsup N and then let R→∞ with T fixed. The chance that a random primitive residue column has no primitive lift in its cone box is exp(−Ω(T² log T)), since the unconditional fraction of primitive residues is ∏_(p|N)(1−1/p²)≥1/ζ(2). This argument accounts for all large primes; unlike the worst-case bound, it does not charge every possible power of N against the same hostile grid.

## 2. Transfer from columns to marked solutions

The first column of a uniform element of SL₂(Z/N) is uniform among primitive residue columns: each such column has exactly N second columns completing determinant one. For a fixed seed the conjugation map from that group to the seed's congruence orbit has fibers of identical cardinality (centralizer cosets), so it induces the uniform law on that orbit. A mark with **no** good conjugator can only occur when a randomly selected conjugator is bad. Thus the same exceptional fraction bounds unsuccessful marks, orbit by orbit. The bounded seed catalogue is fixed for C; since congruence orbits are identical or disjoint, the bound persists for their union. When passing from matrix precision to root/witness precision, division by two uses at most a fixed dyadic refinement and bounded projection multiplicity, which does not affect the claimed tail.

A successful cone column has size O(NT). As in the [positive-cone construction](https://github.com/eliottcassidy2000/math/blob/a14829c61533d0ab328fe028e8e7b346938463c9/research/square_sum_marked_conflict_height_four_positive_conjugator_20261214.md), complete it by a Bézout column of the same size and take the orbit-prescribed shear parameter modulo N with size O_C(N). The cone then gives positive distinct roots, and the quadratic conjugation gives height O_C(N⁴T²). This proves the quantile theorem.

The [conjugacy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0a74db7f59b01ae1c257dc97a60df31fb2fcffc5/abstract-concepts/square-sum-periodic-palette-conjugacy-lift.md) keeps the mark invariant under centralizer choice. Here that invariance is exactly why a statement about random conjugators can be pushed to marks, while an adversarial example for a single chosen column cannot establish a lower bound for a mark.

## Finite-N factorial moments remove the logarithm in every fixed mean moment

In fact the tail estimate is uniform for all sufficiently large T with `T⁴ log(2T)≤c₁ log N`, for a small positive absolute c₁. Keep k=floor(T²/4), but use R=N^(1/k). In a chosen subset of k eligible primes p≤R, the product d of the primes is ≤N. To hit at least one cell at each of the k primes, the residue pair (a₀,c₀) must lie in one of at most T^(2k) CRT classes modulo d; each such pair has probability at most (1/d+1/N)²≤4/d². Therefore the union bound over subsets is at most
```
4 (T² ∑_(p>T) p^(−2))^k/k! ≤ exp(−c₂ T² log T).
```
The discarded large-prime bound remains O(T²(1/R+log(2NT)/N+T/N)). Since log R=(log N)/k and T⁴log(2T)≤c₁ log N, this is exp(−Ω(T² log T)) as well. This truncated argument uses CRT only at low enough product moduli; it avoids imposing simultaneous uniformity at the entire prime bank.

For any fixed j>0 the uniform estimate and the published worst-case bound together give
```
E[(H_min(σ)/N⁴)^j] = O_(C,j)(1).
```
Indeed integrate the tail through T₀=floor((log N)^(1/5)), using the threshold K_C T² and the uniform exp(−cT²log T) tail. Beyond T₀ the remaining probability is exp(−Ω((log N)^(2/5)log log N)); the deterministic upper bound of order (log N/log log N)² for H_min/N⁴ makes its contribution negligible for every fixed j. Hence the logarithmic loss is needed only for the present worst-case proof, not for any of these fixed mean moments.
