# Actual-prime half-gap runs at growing moduli in every power-scale interval

Fix 7/12 < τ < 1. Use odd consecutive primes, put g_j=(p_{j+1}−p_j)/2, and write D for adjacent absolute difference. There is c_τ>0 such that for all sufficiently large X, **each** interval [X,X+X^τ] and **each** integer
```
2 ≤ M ≤ (log X)^(9/20)/(log log X)^2
```
has a consecutive-prime string of span at most sqrt(log X)+O(1) whose half-gaps give a whole zero-mod-M difference triangle. At every depth d with d+R ≤ c_τ log log X this one string provides R consecutive divisible cells. Each divisor of M is covered simultaneously by the same string. Taking M even supplies parity and, for any odd prime dividing M, odd-prime divisibility together. The string can depend on M, X and τ.

This extends the zero-run lower barrier in [Hardy's fixed-depth analysis](https://github.com/eliottcassidy2000/math/blob/2381e42e2f71b683aeb1812aac637b24e9131f96/research/hardy_gilbreath_fixed_depth_transitions_from_monochromatic_prime_clusters_20261214.md): it puts the growing run inside every power-scale window, allows a growing composite modulus and growing depth, and confines the source to a much shorter prime-value span. It uses the [short-interval consecutive-survivor lemma](https://github.com/eliottcassidy2000/math/blob/2381e42e2f71b683aeb1812aac637b24e9131f96/research/gilbreath-growing-depth-local-gcd.md) from the existing growing-depth gcd work, which itself applies the consecutive clause of [Maynard, Dense clusters of primes in subsets, Theorem 3.1](https://doi.org/10.1112/S0010437X16007296). The source's nonzero witness theorem remains complementary: within the large interval a whole row is not constant modulo any M. Our result is a *lower* bound for what run lengths are possible, not a uniform upper bound.

## Modular template with growing modulus

Let L=log X and k=floor(L^(1/20)). The cited short-interval lemma gives at least κ_τ log L consecutive prime survivors amongst any admissible family of k distinct positive offsets bounded by L^(1/2), translated to a position inside the interval. Choose offsets
```
b_i = 2 M ell_i,
```
with ell_i distinct primes in (k, sqrt(L)/(2M)]. There are at least k choices uniformly in the displayed range: the upper endpoint is at least (1/2)L^(1/20)(log L)^2, so the prime number theorem at that smallest endpoint gives more than k primes above k, for all sufficiently large L. Integer rounding and a fixed smaller constant in the upper cutoff do not affect this argument.

For a test prime s≤k, none of the ell_i is s. If s divides 2M all the offsets are 0 modulo s, so they omit a class. Otherwise all the offsets are nonzero modulo s, so they omit the zero class. If s>k the number k of offsets is too small to fill the residue classes. Thus the family is admissible without any distribution hypothesis for primes in progressions of growing modulus.

All the consecutive survivors from the lemma have the same residue modulo 2M, and lie in a single interval of span at most sqrt(L). Every one of their half-gaps is a multiple of M. Absolute differences preserve this property regardless of branch signs. A string of N primes has exactly N−1−d full cells in degree d before truncation, proving the claimed two-parameter bound after reducing κ_τ by a fixed factor.

## Consequence for the intended upper bounds

For d+R=o(log log X), modular zero-run exclusion fails even if all underlying primes in the witness lie less than sqrt(log X)+O(1) apart from first to last. Consequently neither merely controlling unusually large prime gaps nor requiring a small total span is a sufficient mechanism to exclude such runs. This does not contradict Cramér-scale gap bounds, and it is not a counterexample to the anchored Gilbreath conjecture. The step from some interior witnesses to a wall obstruction is absent.
