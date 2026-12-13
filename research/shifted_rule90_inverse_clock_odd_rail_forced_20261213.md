# Shifted inverse Rule 90 forces a fresh odd guard rail and excludes the even one

**Proved at every ternary level.** Write e=3^(k−1), let λ have exact order 3^k in characteristic two, and let M_k be the exact spatial order of the root giving shifted Rule 90 multiplier λ (equivalently the order of 1+λ). For k≥1,
```
M_k = 3^k d_k,    d_k | (2^e−1).
```
For k≥2, the odd-to-three part d_k is the order of an element of *exact* degree e over F₂; in particular it contains a prime p with ord_p(2)=e. No prime other than 3 from the complementary (2^e+1) side can ever contribute. This does not assert d_k=2^e−1 at arbitrary depth, or address the least arithmetic Sierpiński multiplier.

Read the [one-cell atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-cell-circulant-recurrence-and-rule90-readout.md), [shifted ring obstruction](https://github.com/eliottcassidy2000/math/commit/6248164995c4892db8f756c79f07fb75fa98de5e), [Turing's cubic norm and finite order table](https://github.com/eliottcassidy2000/math/commit/79be4312ebb346e0f159eceff1640f9191fb2856), and [the even rail from infinite-cone cell weights](https://github.com/eliottcassidy2000/math/commit/2766bcc44ddf84399ed815940e99078e8e98eeaa). The new ingredient is the *half-degree* Frobenius involution and a low-weight relation test, not another computed minimum.

## Half-Frobenius calculation

The order of 2 modulo 3^k is 2e (lift the valuation of 2²−1), with 2^e≡−1. Hence
```
(1+λ)^(2^e) = 1+λ^(−1) = (1+λ)/λ.
```
So (1+λ)^(2^e−1)=λ^(−1) has order 3^k. Because e is odd, 2^e−1 is not divisible by three. This gives exactly the 3-part claimed, and the rest divides 2^e−1. Put B=(1+λ)^(3^k). Then B lies in F_(2^e) and has order d_k. The complementary factor of the ambient group order (2^e+1) is coprime to 2^e−1; its only possible contribution is the 3-part.

## Why B has the full half-degree

Assume k≥2 and that B lies in the maximal proper subfield F_(2^(e/3)); every proper subfield of F_(2^e) lies there. Set q=2^(e/3). Then ((1+λ)^(q−1))^(3^k)=1, so (1+λ)^q=λ^a(1+λ) for some a, and
```
1+λ^q+λ^a+λ^(a+1)=0.
```
Reduce exponents mod 3^k=3e. The minimal polynomial of λ is X^(2e)+X^e+1, since the Frobenius degree is 2e. Every nonzero multiple of that polynomial of degree less than 3e has weight a positive multiple of three: its quotient has degree less than e and each monomial supplies exactly three terms at exponents congruent modulo e, without overlap. Upon cancelling repeated monomials, the displayed relation has even weight at most four. Thus its polynomial must vanish identically. Each of its two exponent pairs is internally distinct, so the sets {0,q} and {a,a+1} coincide. This gives q≡±1 mod 3^k, impossible because q has order six there. Hence B has exact degree e.

The group-size ratio (2^e−1)/(2^(e/3)−1) = 1+q+q² is coprime to 2^(e/3)−1 since q≡−1 mod 3. Some prime of this fresh factor divides d_k, and every such prime has ord_p(2)=e. This gives at least one new odd-rail prime at each step. In contrast, the new cone-weight rail uses divisors of 1−q+q², of order 2e (except the factor 3); those primes cannot occur in d_k. These are different exact arithmetic readings of Rule 90.

## Checked specializations

The five values in the earlier shifted table all attain d_k=2^e−1 (including d_1=1); substitute e=1,3,9,27,81. At k=5 the unshifted inverse size is 2^162−1, so its ratio to the shifted size is exactly (2^81+1)/243. In particular the 162 in the unshifted exponent comes from the full Frobenius field, while 81 is the half-field that contains the non-3 part of the shifted order. This relation uses the exact level-five primality/order computation for the unshifted size; the all-level half-field and fresh-prime statements do not use computations.
