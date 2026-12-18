# Exact split-wheel prefix and its allocation-independent slack threshold

The [one-prime loss theorem](https://github.com/eliottcassidy2000/math/blob/faeeba3818652ccffbc75d02993b5348890ba253/research/hardy-littlewood-covariance-wheel-budget-one-prime-loss.md) bounds the separate-cap optimum between two adjacent tail sums. **Only those two values are possible.** A feasible support of any given cardinality can always be replaced by the initial allowed-prime segment of that size without increasing any individual box.

Let p_1<p_2<… be the allowed primes, P_j their cumulative product with P_0=1, and R_j=∑_(i>j)p_i^(-3). Sort the distinct prime factors of a feasible support as r_1<…<r_m. Assign p_i to the box holding r_i (erase duplicate and repeated factors first). Since p_i≤r_i, no box product grows, and the reward strictly increases unless the support already was the prefix. Thus under any number of independent multiplicative caps the unique optimal support is the longest feasible prefix. For two caps A,B≥1, let K be maximal with P_K≤AB. If K>0 the optimum is R_K exactly when P_K has a divisor in [P_K/B,A], and is R_(K−1) otherwise by the cited one-prime allowance. If K=0 the optimum is R_0.

## Universal slack for a prescribed prefix

The maximum ratio of consecutive divisors of P_K is exactly
```
Γ_K = max_(1≤j≤K) p_j/P_(j−1).
```
At stage j the two log-divisor lists are the previous list and its translate by log p_j. Each has the previous gap bound. If the two overall ranges overlap, joining the lists creates no larger gap. If disjoint, the gap between ranges is log(p_j/P_(j−1)). This proves the upper bound. Whenever p_j>P_(j−1), there are no divisors of the final P_K strictly between P_(j−1) and p_j: any divisor below p_j can use only earlier primes. This proves equality. The same proof works for increasingly ordered pairwise coprime integers.

Thus **AB/P_K≥Γ_K guarantees that P_K fits for every split of the caps**. The candidate interval either includes 1 or P_K, or lies between them and has a ratio at least the maximum internal gap ratio. This threshold is sharp over real-valued caps for a prescribed prefix: take an interval strictly inside a largest divisor gap and let its endpoints approach the two divisors. Its upper endpoint is A and P_K divided by its lower endpoint is B. This is not a claim that the relaxed largest prefix remains the same as the combined budget is varied. For the prescribed prefix 5·7, Γ_2=5, so any split with combined capacity at least 175 fits that prefix, although it might fit more primes.

## Several boxes

Under m separate caps, erase the largest m−1 primes from the combined-budget prefix (or all primes if fewer). If anything remains, the total log load is now at most total capacity minus (m−1) times the largest remaining item. Feed consecutive items to each of the first m−1 boxes until an item fails to fit; each such box wastes strictly less than one largest item, so the last box accepts all remaining items. Hence the optimum prefix index is between max(0,K−m+1) and K. For more than two boxes this is a range of actual tail values, not every real value between two bounds.

This treats freely chosen box factors in the missing-prime support functional. It is not an exact worst-phase covariance constant and does not apply to linked factors such as t,t²+1,t²+4.