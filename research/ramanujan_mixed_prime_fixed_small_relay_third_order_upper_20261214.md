# A fixed small relay improves the third-order full-denominator upper bound

Write P=p_n, S=Σ_{i≤n}p_i, Q=Σ_{i≤n}p_i². The global full-denominator minimum on the first n prime sheets is at most
```
S/2 + sqrt(Q/(2π)) + (1+1/(2sqrt(2)))P + o(P).
```
This is an upper bound, not a third-term asymptotic equality. It refines the [three-weight parity relay](https://github.com/eliottcassidy2000/math/blob/afe1a0cf15434aabe3b89d24a7ceaef70af73af5/research/mixed_prime_parity_relay_closes_global_gaussian_asymptotic_20261214.md), which matches the first two terms. The critical saving is that the first control amplitude need not move with the second.

## Keep a=30 fixed

Use the two schedules (a,a,2b) and (2a,b,b) on sheets 2,3,5 with a=30 and b a positive multiple of 30 larger than a. Their prefix products after weight 2b agree in F₂ since (1+z^a)²=1+z^(2a) and similarly for b. Let U be the common total weight at or below 2b, and v the largest weight at or below 2b in the second schedule. It satisfies v<2b (uncontrolled weights are prime; 2b is composite). The highest remaining monomial in the difference of residual polynomials is z^(U−v) from the last prefix in the second schedule; the first schedule stops at degree U−2b. The two bit-series have the same saturated parity since the least ordinary weight 7 is not changed. As in the relay, dividing by (1+z)² and multiplying by z forces opposite bits at c=U−v−1. So at least one star has the full denominator there.

Place the cutoff 2b at the least multiple of 60 at least the prime where the cumulative sum of uncontrolled weights crosses S/2. Then U=S/2+O(P) and c=S/2+O(P). By partial summation from the prime number theorem the sum of primes through x is asymptotic to x²/(2 log x), hence 2b/P→1/sqrt(2). The modified weight total in each schedule is S'=S−10+2a+2b, so
```
S'/2 = S/2 + P/(2sqrt(2)) + o(P).
```
In particular both control schedules leave all the top primes ordinary and their own weights eventually stay below P.

## Control the absolute moment at the P scale, not the Gaussian scale

Let X' and M' be the modified selected sum and selected maximum. For both schedules E(P−M')=o(P): for each fixed k the k largest ordinary primes all have ratio tending to one relative to P, and the chance none of their independent bits is active is 2^(−k). Thus the star cost at this c is
```
S'/2 + P + E|X'−P−c| + o(P).
```
To compare the last term with the original centered prime sum, condition on the three controlled bits. The centered sum Y of all other bits is symmetric, independent of these bits. For both the modified centered read X'−P−c and the old centered prime sum, the leftover shift has absolute value O(P), since S'/2−P−c=O(P). Symmetry gives
```
E|Y+d| − E|Y| = E (|d|−|Y|)_+.
```
Uniformly in |d|=O(P), the right side is o(P), since Y/σ converges to a standard Gaussian and P/σ→0 for σ=√Q/2. Thus E|X'−P−c| equals the original centered absolute moment up to o(P), not merely O(P). The [prime-bank moment estimate at this precision](https://github.com/eliottcassidy2000/math/blob/f7c98df0de53471d7fe2d8d411b5622b42aff179/research/mixed_prime_singleton_star_prime_bank_gaussian_cost_third_term_20261214.md) supplies sqrt(Q/(2π))+o(P). This proves the upper bound.

The distinction is between paying for a control in the mean and moving a nearly symmetric median. The former costs half the extra amplitude at third order; the latter does not cost at that order. This uses the [observed-high-bits separation](https://github.com/eliottcassidy2000/math/blob/85ccb78abe283885f532fe9f6bc45c5527bb7006/research/ramanujan_mixed_prime_signed_star_uniform_maxima_surcharge_20261214.md). Nothing here proves a third-term lower bound for arbitrary trades or settles Erdős #600.
