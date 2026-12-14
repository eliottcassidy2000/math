# From cubic wheel holes to an unconditional bound on actual packet starts

The [cubic image calculation](https://github.com/eliottcassidy2000/math/blob/31668691a6149d2d6b73008177ffd20474c85ec7/research/gilbreath_cubic_middle_prime_wheel_rank81_20261214.md) counts missed residue classes prime by prime. An exact pair-counting inequality turns it into an unconditional bound on possible starts even when the polynomial pattern is locally admissible at every prime.

**Theorem.** Fix a genuine integer cubic F(j)=a*j³+b*j²+c*j+d with b²−3ac nonzero. Take N consecutive parameter values with increasing offsets, subtract the first offset, and consider prime packets obtained by translating those offsets. In any interval of width X containing starts above N, for every fixed 0<ε<3, if X≤N^(3−ε), the number of prime packet starts is O_(F,ε)(N/log N). The same bound holds for consecutive-prime realizations, since that adds restrictions. The bound is uniform in the interval location and parameter start. For a genuine quadratic the same argument gives O_(F,ε)(N/log N) at X≤N^(2−ε). This does not assert that any start exists. If starts at or below N are also permitted, the trivial additional count of positive prime starts there is O(N/log N).

## The local-to-global conversion

If p≤N, the parameter block contains a full set of residues. For cubic p≥5 not dividing a(b²−3ac), at most nu_p=(p−chi_p(-3))/3 starting residues can survive. This is exact at the level of the local wheel. For a quadratic at odd p not dividing the leading coefficient, nu_p=(p−1)/2. Requiring actual labels above N matters: prime labels equal to a wheel prime would otherwise be allowed to be zero modulo that prime. A fixed finite exception list does not affect the leading term.

Let M be the number of surviving distinct starts in an interval of width X≥2. If the classes at p have occupancies n_i, the ordered distinct pairs equal mod p are at least M²/nu_p−M by Cauchy–Schwarz. For each ordered distinct pair x,y, the sum of log p over the primes dividing x−y cannot exceed log |x−y|≤log X. Summing in the two orders gives
```
M (sum_{p<=N,good} log(p)/nu_p − log X)
 <= sum_{p<=N,good} log(p) − log X
```
when M>0. This is the elementary larger-sieve inequality in the needed form. The numerator is O(N) by Chebyshev. In the cubic case 1/nu_p=3/p+O(1/p²), so the sum on the left is 3 log N+O_F(1) by Mertens' prime sum. In the quadratic case it is 2 log N+O_F(1). The denominator is at least ε log N+O_F(1), proving the claimed endpoint scales. The constants can depend on the fixed coefficients via the excluded primes.

For example, the [actual j³−j packet](https://github.com/eliottcassidy2000/math/blob/61fb8037e90e5b4fa7e7b80223918d567dda2057/research/heraclitus_gilbreath_cubic_prime_wheel_complete_admissibility_20261214.md) has no local wheel obstruction at any length, but even in an interval of width N^(5/2), the starts of N-label realizations above N occupy at most O(N/log N) integers. This is a count for one fixed polynomial shape, not a bound on the number of arbitrary tapes with a zero third row. Nor does a sparse set of starts imply an upper bound on the longest packet. The conclusion uses divisibility of the *same* integer differences across primes, not statistical independence of wheel events.
