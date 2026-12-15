# Many disjoint prime panels have logarithmic collars and two composite completions

**Unconditional.** Fix an even squarefree modulus Q_0, a unit class a_0, an integer r≥2 and any η>0. For all sufficiently large X there are at least X^(1−η) disjoint actual consecutive-prime panels in [X,2X+O(log X)], each with at least r core primes in class a_0 modulo Q_0. Both immediate exterior collars win throughout and stay ≥c log X for some fixed c>0. Both forced zero-completion candidates are composite. The constant depends on the fixed inputs, including η. The target r does not yet grow at a quantified rate with X; and the lower count is not a conditional frequency among all guarded cores, or a result at the prime-2 wall.

Keep the fixed tuple geometry, marked classes, and phase x≡b mod W of the [logarithmic guard construction](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md). Put Y=floor(ε log X/10); the protected window contains all true neighbors needed in the two-sided construction. Instead of keeping just one positive term in Banks–Freiberg–Maynard's weighted partitioned sum, count them.

## Uniform mass on the same phase

In the proof of [Banks–Freiberg–Maynard, Theorem 4.3(i), pp. 16–17](https://arxiv.org/pdf/1404.5094#page=17), write w(x) for the square of the divisor-sum weight and g(x) for the parenthesized prime and collision score. Its positive weighted sum is bounded below by
```
sum_phase g(x) w(x) ≫ X/[W(log X)^k].
```
Here m,k and the smooth test weights are fixed; choose δ small for their positive bracket, k large in terms of those parameters, and then ε sufficiently small as in the theorem. This lower bound is the displayed positive bracket times X/(W B^k), with B=(φ(W)/W)log X≤log X. It is uniform over the allowed tuples and reduced phases in the theorem, so the logarithmically moving offsets introduce no new error. A positive summand certifies the required singleton occupations; also g(x)≤k.

The same proof gives uniformly bounded divisor coefficients λ for the fixed test functions. Thus
```
w(x)^2 ≤ C_k · product_i τ(x+h_i)^4.
```
Hölder reduces the phase sum of w² to fixed moments τ(n)^(4k) on the k **same reduced progressions** n≡b+h_i mod W. No equidistribution of prime neighbors is being used.

## An elementary moment bound retains the full phase factor

Let M=2^(4k). The inequality τ(n)^(4k)≤d_M(n), where d_M counts ordered M-factorizations, follows on each prime power: record for each exponent level the subset of divisors whose exponent reaches that level. The 2^(4k) counts of subsets determine the original divisor tuple and sum to the prime exponent. Multiply across primes.

For any reduced class c mod W,
```
sum_(n≤3X, n≡c mod W) d_M(n)
 ≪_M (X/W)(1+log X)^(M−1)
      + X^(1−1/M)(1+log X)^(M−2).
```
Indeed select one largest factor of an ordered factorization (at most M choices). The product d of the remaining M−1 factors is ≤(3X)^(1−1/M). If gcd(d,W)>1, this cannot contribute to a reduced class; otherwise the last factor is in one residue class modulo W and has at most 3X/(dW)+1 choices. The reciprocal sum over ordered M−1 factors is bounded by the product of their harmonic sums. The number of such tuples with product at most Z is ≤Z(1+log Z)^(M−2), by summing over the first M−2 and flooring the last. This yields the two terms.

Choose ε so small that W≤X^(2ε)≪X^(1/M), in addition to the partitioned sieve's other requirements. It follows that sum_phase w² ≪ (X/W)(log X)^C for a fixed C. Using only the full-interval moment would lose the phase factor in the next step.

## From mass to protected, disjoint panels

Let U be the successful starts. The positive contribution is at least the whole signed sum and at most k sum_U w. Cauchy–Schwarz now gives
```
|U| ≫ (X/W)/(log X)^(2k+C).
```
All starts are in the same residue class mod W, while the protected window has length Y≪log X and W=X^(ε+o(1)) by the prime number theorem (omitting at most one prime ≤w changes its logarithm by O(log log X)). The full augmented panels, including both true neighbors, are therefore disjoint. Choose ε<η/3 as well, absorb the fixed logarithmic loss, and obtain the announced bound. This gives actual neighboring primes on both sides, and neither the weights nor the count requires comparing separately sampled exit marginals.

This counts panels at fixed length target with a genuinely growing protected height, and gives e.g. X^(0.99) disjoint examples in every large dyadic window with c fixed for that exponent. To quantify length growth one still needs a uniform estimate for the partitioned sieve as m,k grow, including the constants in the phase mass and the divisor moment.
