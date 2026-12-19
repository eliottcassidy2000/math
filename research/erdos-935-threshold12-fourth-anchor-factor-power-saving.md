# The threshold-12 fourth anchor reduces the global count to X^(1/48)

In the discard-one [interior overlap example](https://github.com/eliottcassidy2000/math/blob/41084f8073d4aa261595c52dbd39f0ca3cda777d/research/erdos-935-overlapping-channel-interior-load-and-finite-arrangement.md), the three sites have positive valuations at least 12. The remainder-8 site is a fourth power W⁴. The [local order classification](https://github.com/eliottcassidy2000/math/blob/00b3ec118731e729cc0b98f27b6fd820a9d54866/research/erdos-935-threshold-twelve-interior-pack-exact-adelic-orders.md) puts it in the middle or on the right, so W⁴−1 is always one of the other two sites. The [root sieve](https://github.com/eliottcassidy2000/math/blob/5892ec683d347a570b1b24a059679a1665b8eeb0/research/riemann-erdos935-threshold12-global-fourth-anchor-sieve.md) counted by W and saved four logarithms. Factoring before counting unconditionally gives **O(X^(1/48))** candidate starts up to X, for all four surviving orders together.

## Exact short factors

Factor
```
W⁴−1=(W−1)(W+1)(W²+1).
```
An odd prime dividing W−1 or W+1 cannot divide either of the other factors: reducing W to ±1 gives 2. If W is even, W−1 is odd, hence itself 12-full. If W is odd, exactly one of W−1,W+1 is 2 mod 4; divide it by 2. Its odd part is 12-full. So in all cases one of
```
W−1,    (W−1)/2,    (W+1)/2
```
is a positive 12-full number, using the stated case split. Each of these three affine maps is injective on its domain and the resulting value is O(X^(1/4)). For the two singleton menus {1} and {5}, the extracted factor in fact keeps the *same* allowed remainder at each odd prime. The arithmetic mechanism is the [named squareclass-factor principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/dominant-monomial-squareclasses/README.md): isolate a factor before counting, rather than classifying it by a residue of the whole product.

For completeness, for any fixed k≥2 there are O_k(Y^(1/k)) k-full integers up to Y. Decompose a k-full number as a^k∏_(1≤s<k)b_s^(k+s) by the remainder of each prime exponent modulo k. Then count a for each tuple (b_s), dropping coprimality restrictions for an upper bound. The multiplier sum is bounded by ∏ζ(1+s/k), which converges. Taking k=12 and Y=O(X^(1/4)) proves the claim.

## Generalization and the discard boundary

Let a≥1 and k≥2 be fixed. In any two consecutive sites W^(2^a)−1, W^(2^a), suppose the first loses a factor at most B when keeping only primes of valuation ≥k. At every odd prime of W±1 the valuation in W^(2^a)−1 equals the valuation in the corresponding linear factor. Indeed the other terms in the iterated doubling factorization are all 2 modulo that prime. Use the same odd linear factor as above. Its discarded part divides that of the previous site and is at most B. Thus the number of such roots with W^(2^a)≤X is at most
```
O_k(X^(1/(2^a k)) · B^(1−1/k)).
```
To see the B-dependence, sum O_k((Y/b)^(1/k)) over possible positive discarded parts b≤B. For bounded B this retains the polynomial saving. The dyadic perfect-power anchor is exact: the proof does not allow a growing multiplier on W^(2^a), and its argument uses the neighbor one unit *below* the anchor. It neither establishes the existence of a global triple nor resolves #935.
