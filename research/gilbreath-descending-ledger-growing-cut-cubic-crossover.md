# The descending-ledger majority star has a cubic crossover

[Hadamard's descending-word cut law](https://github.com/eliottcassidy2000/math/blob/ca0df737cf8a9dab06ca6fb9fdbbf9384796be55/research/hadamard-descending-ledger-giant-name-borel-law.md) fixes the number k of remaining blocks. The same exact likelihood ratio reveals a new scale when k grows. Sample uniformly from the descending marked word on n names. A **majority star** means one block contains more than n/2 labels and every remaining quotient edge touches that block. If k→∞ and k=o(√n), the probability of a majority star tends to
```
1                         if k/n^(1/3) → 0,
exp(−sqrt(2 c³))          if k/n^(1/3) → c in (0,∞),
0                         if k/n^(1/3) → ∞.
```
This is the majority-star event specifically; it does not classify all nonmajority quotient trees.

## Exact comparison experiment

For any k choose a minimum g and an admissible future star order with common mass 2^(1−k) per pair (g, order), as in the fixed-k theorem. This is normalized for each k since there are 2^max(0,g−1) orders for g. Independently choose the k−1 small block sizes B_i IID Borel(1), and put S=sum B_i. Then the exact finite probability of a majority star is
```
E[ 1[S<n/2] R_n,k(S) ],
R_n,k(S)=exp(S) (1−S/n)^(n−S+k−4) prod_(j=k)^S(1−j/n).
```
The original multinomial count yields this expression term by term and does not require k fixed. Every counted state has a unique majority center, and summing over its possible marked orders leaves the same likelihood for each vector of small sizes.

For f(y)=log(1−y/n), integral comparison of the decreasing sequence gives, on S<n/2,
```
log R_n,k(S) = (k−4) log(1−S/n) + O(S/n + k²/n),
log R_n,k(S) ≤ (k−4) log(1−S/n) + O(k²/n).
```
Indeed the integral from zero to S is −S−(n−S)f(S); replacing that integral by the sum from 1 to S incurs an error between f(S) and zero. Omitting the first k−1 terms adds O(k²/n). In the small-S range the same estimate holds if the displayed product is empty (S≥k−1).

## Stable cut clock

The Borel Laplace transform q(t) solves `q=exp(−t+q−1)`, by the progeny recursion of a Poisson(1) branching tree. Hence `q(t)=1−sqrt(2t)+O(t)` as t→0. It follows that S/k² converges to a positive random variable Y with Laplace transform `E exp(−tY)=exp(−sqrt(2t))`. When k=o(√n), S/n→0 in probability. If k³/n is bounded, the log ratio becomes `−kS/n+o_prob(1)`; the error in expanding the logarithm is O_prob(k⁵/n²)=o(1). Since the likelihood ratio capped to S<n/2 is bounded above by exp(O(k²/n)), expectation passes to the limit. At k³/n→c³ this yields the displayed expression. When k³/n→∞, the upper log bound gives R≤exp(−(k−4)S/n+o(1)) wherever S<n/2. Positivity of Y then makes its expectation tend to zero.

At critical scale the conditional law of S/k² given a majority star is the exponential tilt of Y by exp(−c³Y); this follows by inserting any bounded continuous test function in the same expectation. Also, the minimum-name law and its subsequent update choices are exactly independent of S on the majority-star event, because the finite likelihood depends on S and not on the marks. The time-scale comparison is between the Borel sum of order k² and the marked likelihood penalty k/n, not the first occurrence of a second macroscopic block. This is a result about abstract ordered repair ledgers, not about prime adjacency.
