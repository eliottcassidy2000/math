# Connected prime-wheel boosts are controlled by whole-port collision packets

Extend the [all-order distinct-veto formula](https://github.com/eliottcassidy2000/math/blob/e7bb97a180131c7292782c0676b708f7bece7e79/research/gilbreath-wheel-all-order-interaction-decay.md). For an admissible pattern with m mandatory sites and a port set T of size r≥2, let I(T) be the alternating sum of log singular-series ratios over subsets of T. There is a uniform formula, **even when all offsets move**:
```
I(T) = (−1)^r Σ 1/p + O_(m,r)(1),
```
where the sum is over primes p>2(m+r) for which all ports in T have the **same active veto** (their common residue is not a mandatory residue). Partial collisions cannot make this interaction grow without bound.

There is also a converse model construction. With any fixed number k of distinct named ports, prescribe nonnegative weights w_B for subsets B of size at least two, with Σ_B w_B≤1. For every large X there is a single admissible offset pattern of span at most exp(O_(m,k)(X)) such that for every T, |T|≥2,
```
I(T) = (−1)^|T| log log X · Σ_(B⊇T) w_B + O_(m,k)(1).
```
In particular all three pair interactions can grow without bound while their triple interaction stays bounded. This programs finite local densities of admissible offset sets, not literal placements inside a prescribed shortest bridge or prime occurrences.

## Why only a full collision can grow

A prime where any port is inactive contributes zero. Otherwise let the active veto partition of T have b blocks. Grouping the signed subset sum by which veto blocks are hit gives
```
I_p(T) = (−1)^(r−b) Δ^b log(1−x/a)|_(x=0),
```
where a=p−ν_p(H) is the number of allowed start residues. For an untouched block of size n the only local term contributes (−1)^n, whereas summing over its nonempty subsets gives (−1)^(n+1). Multiplying these factors yields the displayed difference. The integral finite-difference formula bounds its absolute value by (b−1)!/(a−b)^b, so b≥2 contributes a uniformly summable O_(m,r)(p^(−2)) when p>2(m+r). If b=1 the value is (−1)^(r−1)log(1−1/a)=(−1)^r/p+O_m(p^(−2)). Small primes contribute a uniformly bounded amount because all joint survivor counts are positive integers and there are finitely many possible local tables. This proves the uniform approximation; it also gives the exact sign for every active partition.

## Program the collision packets on one common CRT clock

Fix the mandatory offsets, if desired, by using distinct multiples of one primorial W covering primes through 2(m+k). Also require every port to be 0 mod W, so all small primes are admissible. For primes p>2(m+k) through X, allocate disjoint packets labeled by B, of reciprocal masses w_B log log X+O_(m,k)(1). This is possible by the prime harmonic sum and greedy consecutive packet selection, since overshoot of each packet is bounded by the next reciprocal and Σw_B≤1. At every allocated prime prescribe exactly one collision block B, keeping all other ports distinct from one another and all ports outside the mandatory residues. At every unallocated p in the range use distinct active ports. At most m+k residue values are needed, so these instructions are possible independently.

Use CRT for each port and choose lifts in distinct translates of the common modulus's interval so ports are distinct and avoid the mandatory offsets. The log of that modulus is O(X) by the elementary Chebyshev bound, and the full span is exp(O_k(X)). For primes above X, every full collision divides some nonzero pair difference. A number of size exp(O(X)) has at most O(X/log X) prime divisors larger than X, so the uncontrolled harmonic tail is O(1/log X), uniformly for this finite set of ports. Above the small wheel no pattern can exhaust a prime, so global admissibility is automatic. A whole subset T collides exactly at the allocated packets B containing it, up to the harmless tail. The first formula now gives the claimed leading profile.

The [cross-fold seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) insists on keeping the named port. Three archive draws suggest the same separation: [March metagraph versus Petersen](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61) distinguishes pair incidence from object membership, [July CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76) keeps the full joint residue key, and [October weight-graded loop predictors](https://github.com/eliottcassidy2000/math/commit/62e239388dcc8c0da7c4eb8ac0bf8eeab412066e) motivate separating first-order growth from higher-order bounded corrections. None substitutes for the leading Gilbreath column.
