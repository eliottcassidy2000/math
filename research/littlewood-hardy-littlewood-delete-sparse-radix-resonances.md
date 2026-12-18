# Short radix resonances can be deleted from the actual twin pool

The [fixed-histogram obstruction](https://github.com/eliottcassidy2000/math/blob/53b55d0500c5854d14c9a441fbae612bf59d6cf7/research/littlewood-hardy-littlewood-fixed-histogram-mersenne-mixing-barrier.md) and the [exact missing-root example](https://github.com/eliottcassidy2000/abstract-structures/blob/290920d6a17c483d9b9136aedc2b5b0e6c239bff/abstract-concepts/fixed-digit-histogram-mersenne-complement-obstruction-twin-carries.md) show that a synthetic integer model can have large power-sized residue bias. The [actual middle-radix twin test](https://github.com/eliottcassidy2000/math/blob/9815c96a91daa71ac4554855c4a6ea7b62739114/research/hardy-littlewood-two-mark-off-diagonal-carry-test.md) has a complementary deletion rule: **all middle radices with short multiplicative order can be removed, even in products arbitrarily large within the prescribed band**. This strengthens the [independent short-order prime-weighted deletion](https://github.com/eliottcassidy2000/math/blob/2a5113782edfa2fc00830d4f7ad107955237a256/research/weil-hardy-littlewood-fixed-histogram-periodic-wheel-cube-and-mass.md) in the middle band by requiring only one resonant factor and using its exponentially large lower cutoff. More generally any bounded-complexity family of sparse radix relations can be removed with a quantitative price.

## A log-product budget

Write L=log X, Y=exp(sqrt L), and keep the middle primes Y<p≤X/Y of the earlier test. Fix a nonzero integer D, which may depend on X. Remove every report in which either radix divides D, independently of the exponent matched by the report. In the one-start pool, after division by L², the deletion costs at most
```
O(X log |D|/(YL)).
```
This requires no hypothesis about primes, not even that the tested starts are prime. To see it, at a mark n+d (here d=1 or 3), sum the exceptional valuation weights over *all* positive integer starts n≤X:
```
Σ_n Σ_(p|D,p>Y) v_p(n+d) log p
 ≤ (X+d) Σ_(p|D,p>Y) log(p)/(p−1)
 ≪ X log |D|/Y.
```
The first inequality just counts multiples in [1,X+d] at each depth p^a; the sum of the logs of distinct prime divisors of D is at most log |D|. At the other mark the entire bank is pointwise at most log(X+3). Union bound the two possibilities. The same deletion in the two-start normalized pool costs O(X² log |D|/(Y L³)) on actual twin starts, using the standard twin upper bound O(X/L²) for the unrestricted start at the other mark. At no point is the *size of the product of the two marked powers* used.

The [independent one-mark sieve](https://github.com/eliottcassidy2000/math/blob/84a61e7675ade89b1befbe8a19ffae57e8790010/research/hardy-littlewood-delete-short-order-mersenne-radices.md) reaches a larger order cutoff X^o(1). Here the different point is a single log-product bound, with no primality or sieve input, which applies to sparse relations as readily as to orders.

## Consequences

* For fixed base b, take D=Π_(1≤j≤T)(b^j−1), of log-size O_b(T²). Delete every middle prime whose order of b is at most T. Also delete every marked pair whose product of powers has order at most T, since both prime divisors then have order at most T. For any fixed T≤(log X)^C this costs less than X/L^A (respectively X²/L^A for two starts) for every fixed A. Thus at a bin width tied to log X, the original Mersenne mechanism is not itself the main term in the prime-weighted pool.
* The same applies if each forbidden prime divides a nonzero short relation a b^j−c, with 1≤|a|,|c|≤H and 1≤j≤T. The product of all nonzero values has log-size O_b(H² T(T+log(2H))). Thus H and T can both be arbitrary fixed powers of log X. This also throws away short rational near-returns, without requiring the multiplicative order itself to be small.
* More generally, for polynomials of degree at most T, with at most s terms and signed coefficients bounded by H, multiply all nonzero values at b. Its log-size is at most (1+2H(T+1))^s · O_b(T+log(2sH)). For H,T polynomial in log X one may let s grow as a sufficiently small multiple of sqrt(log X)/log log X and still have deletion costs smaller than every inverse log power at the respective scales. Excluding P(b)=0 is essential: such an identity would mark every prime.

This does not assert that all slowly contracting Fourier modes on large allowed CRT products yield one of these short relations, and it does not give cancellation on the remaining actual twin starts. It identifies a discardable part of the positive pool, complementary to the [small-product deletion](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md). The next concrete test is whether near-resonant modes on the remaining CRT products force a short nonzero relation with small coefficient height, or only an approximation of a root rather than an exact congruence. The [Gilbreath prime-mask gate](https://github.com/eliottcassidy2000/math/blob/b90648492bdadb3802987f1ec709a1aaf0d872a9/research/gilbreath-apex-density-ratios-read-fermat-and-prime-mask.md) supplies the useful distinction: a local modular obstruction is not a statement about the simultaneous prime-weighted total.
