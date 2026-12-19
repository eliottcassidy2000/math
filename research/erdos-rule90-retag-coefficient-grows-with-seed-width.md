# The Rule 90 retag coefficient is unbounded at a sharp width exponent

For the synthetic one-parity binary compiler, let alpha(P) be the leading coefficient of the exact dyadic retag cost, so S_k=alpha(P)3^k+C(P) once 2^k exceeds the seed degree. The [low spectrum](https://github.com/eliottcassidy2000/math/blob/9ea5be0847ebda79d119908373af3dd530e7af6c/research/nemenyi-rule90-complete-low-retag-spectrum.md) is discrete below 3/2; in the opposite direction, the maximum over seeds of compressed width at most n is
```
Theta(n^(2-log_2(3))).
```
In fact a uniformly random binary seed on a dyadic-width window typically already has this order, and its mean coefficient is exact.

## Upper bound

Take N=2^k to be the least power of two at least n. Each of the first N rows contains at most n+j sites at time j, hence S_k=O(N²). The nonnegative overlap C from the [exact dyadic recurrence](https://github.com/eliottcassidy2000/math/blob/6335d2395aa86e6d9325804afebf62b692e5ad2d/research/rule90-parity-supported-seed-exact-retag-recurrence.md) implies alpha<=O(N²/3^k)=O(n^(2-log_2(3))).

## Random dyadic window: exact mean

Let N=2^k and sample all N coefficients independently uniformly in F_2. Allow the zero seed with coefficient zero. Treat every seed as padded to degree d=N-1; the overlap recurrence still applies with the padded reversal, since it was obtained by comparing the coefficient at r to the coefficient at N+r in the actual row, and padding only creates more zero terms. In the j-th row, 0<=j<N, all N+j coordinates are nonconstant linear forms of the input bits: if i<=d the constant term of (1+z)^j gives input i; if i>d the top term gives input i-j in [0,d]. Hence E[S_k]=N(3N-1)/4. Each term of C at indices s,r is the product of two fair bits: the low-end form has highest index r, the high-end form has lowest index r+s, so their supports are disjoint. Over all s=1,...,d and r=0,...,d-s this gives E[C]=N(N-1)/8. Therefore
```
E[alpha(P)] = (5N²-N)/(8·3^k).
```
In particular the upper exponent is attained in every dyadic window, hence in every width bound up to a constant factor.

## Typical order

For concentration, a linear form can occur at most twice: each of the index blocks [0,d] and [d+1,d+j] consists of distinct forms, because on the first block the highest input index is i and on the second block the lowest is i-j. Over F_2 distinct nonzero forms are pairwise independent. Hence Var(w_P(j))<= (d+j+1)/2 by grouping repeated forms. Cauchy–Schwarz on covariances gives Var(S_k)=O(N³), without asserting independence across rows. By Chebyshev, S_k >= (3/4-o(1))N² with probability tending to 1. Deterministically C<=N(N-1)/2, so alpha>=(1/4-o(1))N²/3^k with probability tending to 1. The geometric upper bound above makes this a matching typical width exponent.

This concerns synthetic finite seeds, not prime tapes or the Rule 30 problem.
