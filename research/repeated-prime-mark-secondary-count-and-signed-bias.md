# The repeated prime leaves an exact lower-order bias in p²qr counts

The [divisor-balance archive](https://github.com/eliottcassidy2000/math/blob/99181f1707aff5f8323e21f1cfa86527a3413af1/05-knowledge/results/collatz_mod6_20260917_divisor_balance_family.md) left the secondary coefficient open. Combining the [Crișan–Erban semiprime expansion](https://people.maths.ox.ac.uk/~erban/papers/paperDCRE.pdf#page=6) with the named repeated prime closes it, and gives a signed probability law for that prime.

Let P(s)=sum_{p prime} p^(−s), let M be the Meissel–Mertens constant, let L=log X, and fix an integer a≥2. Count distinct integers p^a q r≤X, where p,q,r are pairwise distinct primes and q<r. The count is
```
 X/L [P(a) log L + M P(a) − P(a+1)] + O_a(X log L/L²).
```
In particular the exact constant at the X/log X scale for p²qr is M P(2)−P(3), approximately −0.0565012. The subtraction P(3) is the cost of forbidding the already named squared prime from reappearing in either of the two single slots. It vanishes from the leading term but is not interchangeable with a generic semiprime correction.

## Exact subtraction and the transfer at every order

For a fixed p define π₂ to count semiprimes including squares. The marked count is exactly
```
A_p(X) = π₂(X/p^a) − π(sqrt(X/p^a)) − π(X/p^(a+1))
                               + 1[p^(a+2)≤X].
```
First remove all semiprime squares. Next remove all semiprimes containing p, including its square; the indicator restores that double subtraction. Summed over p, the square correction is O(√X log X) and the indicator is O(X^(1/(a+2))). Because only p is repeated, summing does not multiply-count the desired integers.

Define the formal inverse-log series
```
 f(L)=sum_{n≥1} [(n−1)! log L + C_(n−1)]/L^n,
 g(L)=sum_{n≥1} (n−1)!/L^n,
 C_0=M,
```
using the constants of the cited semiprime paper. For the count divided by X the full expansion is
```
 P(a+a∂_L) f(L) − P(a+1+(a+1)∂_L) g(L).
```
Interpret this at any finite order by Taylor expansion in ∂_L. At a prescribed order J truncate the prime sum at L^(J+3); the discarded contribution after division by X is O(L^(-(J+3)(a−1))) by the trivial count bound. On the remaining primes the shifted logs L−a log p and L−(a+1) log p tend uniformly to infinity and the shifts are O(log L). Expand them to the desired order and extend the summable prime-log moments to all primes. This also makes the first error bound uniform in total absolute error over the named p's, since all bounds were summed absolutely. For a=2, the coefficient at X/L² is
```
 [P(2)−2P'(2)] log L + P(2) C_1 + 2P'(2)(1−M) − P(3)+3P'(3).
```
No finite final crossover is inferred from this expansion.

## The correction suppresses only the repeated prime 2

Let ν_X be the law of the repeated prime when an integer from the counted family is selected uniformly, and w(p)=p^(−a)/P(a). Write R=P(a+1)/P(a). The uniform summed error in the preceding count gives
```
ν_X(p)=w(p)[1 + (R−1/p)/(log L + M − R)] + O_(ell¹,a)(1/L).
```
Thus this is a signed correction to the full distribution, not only a correction to its normalization. In fact 1/3<R<1/2 for every a≥2, so the leading correction is negative only at p=2. To prove the lower inequality at a=2, the positive contribution of p=2 to P(3)−P(2)/3 is 1/24 and p=3 contributes zero. The absolute negative contribution for p≥5 is less than
```
 (1/3) sum_{n≥5, gcd(n,6)=1} n^(−2)
   = (1/3)(π²/9−1) < 1/24.
```
For larger a the reciprocal-prime mean R strictly increases: reweight a to a+1 by 1/p, increasing its mean strictly by the variance divided by the old mean (and the upper bound 1/2 stays strict). In particular
```
TV(ν_X,w) = w(2)(1/2−R)/(log log X+M−R) + O_a(1/log X).
```
The single question “is the repeated prime 2?” attains the leading full TV. This is a statement about a weighted family of integers, not the repeated prime in a uniformly sampled integer or a claim of independence of actual consecutive primes.

Archive links: [the named squarefree/prime split](https://github.com/eliottcassidy2000/math/commit/1b85e96e02dfa37c0b5fdb135ede00913d620756) preserves the collision with the repeated label; [the Petersen star versus triangle test](https://github.com/eliottcassidy2000/math/commit/bba50001d219763be0aba5ec456f519e8781f1a6) is a finite contrast between equal totals and different distributions; [the fixed-prime signed norm obstruction](https://github.com/eliottcassidy2000/math/commit/185863571776cf2f1bd0f8579d4cc24c91cca139) supplies a separate situation where identifying the repeated marked prime matters. The prime-zeta transfer here is a deduction from existing semiprime asymptotics, not a claim of literature priority.
