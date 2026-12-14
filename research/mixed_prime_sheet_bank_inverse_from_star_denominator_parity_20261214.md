# The sheet-bank inverse survives reducing every star cost to one bit

The [controlled singleton-star inverse](https://github.com/eliottcassidy2000/math/blob/c031c4fdc3facebec77063e714bfa7f506daf492/research/mixed_prime_odd_bank_second_prime_center_witness_20261214.md) recovers the bank from exact center costs and their integer second differences. The exact multiplicities are not necessary. With at least two sheets, keep only the bit **does the center cost have the full possible dyadic denominator?** This bit curve recovers all sheet primes except the largest and even determines the rank. One exact zero-center cost recovers the missing largest prime. The last-prime loss with parity-only data is necessary.

## A top-degree recursion that survives collisions mod 2

For increasing sheet primes p₁,…,p_t set
```
Q_t(X) = Σ_{j=0}^{t−1} ∏_{i=1}^j (1+X^p_i).
```
The [weighted-median formula](https://github.com/eliottcassidy2000/math/blob/9596273ce66dae51264950d0f05c06fb1c488a34/research/mixed_prime_singleton_star_parity_constrained_weighted_median_20261214.md) gives cost S−C+F(C)/2^(t−1), where F(C)=Σ_w h_w(C−w)_+ and Σ_w h_wX^w=1+Q_t(X). The full-denominator flag is F(C) mod 2. Its second difference modulo 2 yields
```
h_w mod 2 = flag(w+1) + flag(w−1),    flag(−1)=0.
```
Thus even if exact cost magnitudes and multiplicities are erased we know Q_t over F₂.

Let t≥3. The **highest** exponent of Q_t is d=Σ_{i<t}p_i. Its second-highest exponent is d−p₁. Indeed these two monomials occur exactly once in the last product, and all earlier products top out at d−p_(t−1)<d−p₁. A subset omission of sum p₁ must omit just the smallest prime, so mod-2 cancellation cannot affect either coefficient. Their difference recovers the smallest prime. Now divide exactly:
```
Q_tail(X) = (Q_t(X)+1)/(1+X^p₁).
```
The polynomial on the left is the same prefix-product sum for p₂,…,p_t. For t=2, Q_t=X^p₁ over F₂, so a monomial gives its only remaining visible prime immediately. The recursion stops at Q₁=1. It never uses the last prime, so any larger last prime really produces the same bit curve. The zero-center exact cost is S=Σp_i; subtract the recovered primes to recover it.

With the single exact read S one can use only integer flags at centers 0 through S+1, since h has support at most Σ_{i<t}p_i<S. This is a finite denominator-bit protocol, not a claim about the [unrestricted low-spectrum inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/93b82775eef11552842753c363161bbe2c0cdfae/abstract-concepts/mixed-prime-sheet-bank-inverse-spectrum-cutoff.md), which asks for different data. It is also not robust to arbitrary bit flips without extra redundancy.

For example, {2,3,5,13} and {2,3,5,17} have identical flag curves, but their exact zero-center costs are 23 and 27. The [replay](./mixed_prime_sheet_bank_inverse_from_star_denominator_parity_replay_20261214.js) recovers the entire bank from this hybrid read for all 1,013 subsets of size at least two of the first ten primes. Collisions between subset sums are allowed; the two top-degree terms are what protect the read.
