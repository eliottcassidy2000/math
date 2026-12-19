# Powerful-divisor inversion reaches all thresholds below X^(2/3)

Combine [Kaczynski's powerful-divisor inversion](https://github.com/eliottcassidy2000/math/blob/879b5b3a0fff2e0bec191d5ccb666a83f07b8484/research/erdos-powerful-block-local-law-power-range.md) with [the balanced first-crossing bound](./riemann-erdos367-935-unconditional-two-thirds-exceptional-set.md). For any fixed k and epsilon>0, the joint empirical law on [X,2X] of both powerful-block statistics is at total variation distance
```
   O_(k,epsilon)(X^(−1/3+epsilon))
```
from the same-address profinite law. Therefore the sharp local tail asymptotic holds for Y→∞ uniformly in Y≤X^(2/3−delta), every fixed delta>0. This is not a bound at the pointwise threshold X².

## The cutoff need not be sqrt X

Use the same marked powerful-divisor inversion of an arbitrary test with |f|≤1, fixing one phase of the bounded small-prime ratio. For marked divisor product D, its number of tuples times maximum coefficient is D^o(1); all such D are powerful. A compatible tuple's CRT modulus is at least D/C_k. Truncate at Z=X^(2/3). The local expectation tail is O_(k,epsilon)(Z^(−1/2+epsilon)), by summing D^(−1+epsilon) over powerful D>Z. The finite CRT comparison cost on D≤Z is O_(k,epsilon)(Z^(1/2+epsilon)/X).

For the empirical tail, a term with D>Z implies ∏Q_2(n+i)>Z. For that event, either a single site has powerful part exceeding Z, costing O_k(X/sqrt Z+sqrt X) starts, or the first subproduct to cross Z is in [Z,Z²]. Counting the latter tuples by CRT costs
```
    O_(k,epsilon)(X·Z^(−1/2+epsilon) + Z^(1+epsilon)).
```
The second term is the endpoint error: count O_k(X/D+1) rather than require D≤X. It is no larger than the first at Z=X^(2/3), up to the arbitrarily small exponent. At an empirical start all the absolute inversion coefficients together cost only X^o(1), by the divisor bound. Hence the normalized discarded tail is O_(k,epsilon)(X^(−1/3+epsilon)), as advertised. Comparing to the limiting tail of order Y^(−1/2)(log Y)^(k−1) proves the relative statement.

This supersedes [the separate squarefree-sieve transfer](./riemann-erdos367-935-powerful-block-tail-polynomial-transfer.md) in range. The improvement is exactly the same balancing of one-large-factor cost and endpoint cost that produced the earlier density bound, now inserted into divisor inversion rather than into the tail event alone.


## Named log shares and fixed prime marks transfer too

Nothing in the inversion uses that the bounded test depends only on the two aggregate products. It works for any function of the whole k-vector of named powerful parts. A specified cylinder in any fixed finite prime-address bank is handled merely by adding its fixed modulus to the initial CRT phases. Thus the same absolute error, divided by the tail probability, proves conditional convergence for the named log shares, the overshoot, and any such fixed cylinder throughout Y≤X^(2/3−delta). In particular the [uniform simplex, independent overshoot, and fixed-prime tilt](https://github.com/eliottcassidy2000/math/blob/95d78ed07545816fe77c5f48485f82dc4c93f1a9/research/erdos-powerful-block-tail-allocation-and-prime-tilt.md) transfer unchanged. For the whole valuation profile at a fixed finite set of primes, take cylinders of increasing depth after the limit; the limiting tilted distribution is tight, and convergence of all finite-depth cylinders gives the recorded finite-address law. No growing-bank uniformity is claimed.
