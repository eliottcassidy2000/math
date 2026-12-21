# The first normalized tournament bit forces deep Pascal charges

This is a bridge among the [tournament divisor-state card](https://github.com/eliottcassidy2000/abstract-structures/blob/04b74c9faf053ee321b81e064874311486082761/abstract-concepts/tournament-cycle-divisor-state-and-level11-shadow.md), the [Gilbreath staircase address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), and the [MRB exact degree clock](https://github.com/eliottcassidy2000/math/blob/8a28949e8155fd20fb2b341bf2dc6fb4e0947c6c/research/lagrange-mrb-exact-finite-degree-and-primitive-field.md). It concerns a bit tape across even tournament orders, not the entire binary expansion of one tournament number.

Set f(m) to the least significant bit of A000568(2m)/2^m for m≥4. Give indices 0,1,2,3 any binary initialization; none of the conclusions depends on their values. Reducing the [normalized Burnside formula](https://github.com/eliottcassidy2000/math/blob/fe543f99c78a514bafc0238341b1222dd18cbea5/research/riemann-a000568-fifth-normalized-bit-four-coprime-loops.md) mod 2 gives
```
f(m) = φ(2m)/2 mod 2
     = 1 iff m=p^e for an odd prime p≡3 mod 4 and e≥1.
```
Indeed m even contributes at least two factors of 2 to φ(2m) when m≥4; an odd m with at least two prime factors also does; in the remaining case its valuation is that of p−1.

**Theorem.** Every high binary scale j≥4 forces at least one nonzero Newton coefficient in the *named band* [2^j,2^j+15]. Consequently the first 2^h entries need at least max(0,h−4) common-origin Pascal masks. After any fixed d absolute-difference rows, the first 2^h−d entries still need at least max(0,h−max(4,ceil(log₂ max(1,d)))) such masks. These are parity statements about the tournament tape; they do not certify prime-gap heights.

## Three low anchors reach every high bit

Write a_k=(Δ^k f)(0) modulo two, with Δ the forward XOR difference. Pascal inversion gives f(m)=XOR_{k subset of m} a_k, where subset refers to set bits. Each of 7,9,11 has f=1. For j≥4 choose a low anchor u as follows:

- If j is odd, use u=7. Then u+2^j is divisible by 3 and is 7 mod 8, which no positive power of 3 can be.
- If j=0 mod 4, use u=9. Then u+2^j is divisible by 5, excluding every single-prime power of a prime 3 mod 4.
- If j=2 mod 4, use u=11. Again u+2^j is divisible by 5.

So f(u+2^j)+f(u)=1 modulo two in all cases. Because the addition is carry-free,
```
1 = XOR_{v subset of u} a_(2^j+v).
```
At least one charge lies in the claimed band, and the bands are disjoint. This argument reads a scale-by-scale obstruction without finding a large prime, evaluating a large tournament count, or fitting a binary pattern.

Modulo two, subtraction, XOR, and the reduction of absolute difference coincide. Thus the Newton coefficients after d rows are exactly a_(d+k). The same bands survive whenever 2^j≥d and j<h. This is precisely the parity mechanism in the [Gilbreath dyadic boundary-spike cap law](https://github.com/eliottcassidy2000/math/blob/41b5676fe93573ec3da659d5763350f5f487e09d/research/erdos-gilbreath-periodic-gate-sharp-boundary-cap.md). Used as a **synthetic named gate tape**, the tournament prefix therefore needs cap at least h−2 for a single spike with binary background to remain hot through 2^h updates. The exact cap is two plus the total Newton charge, which can be larger. This does not identify the tournament tape with prime half-gaps, nor does it prove a leading-one assertion about actual primes.

## Where the MRB clock agrees, and where it fails

Restrict the MRB degree-growth indicator to f(m)=1, hence to m=p^e with p≡3 mod 4. The degree clock jumps precisely when p does not divide e (with the double p² jump for e>1 and e≡1 mod p). Therefore the tournament bit keeps all of these prime powers, while the MRB growth bit skips exactly those with p|e. The first disagreement on this restricted set is m=27, corresponding to tournament order 54. A matching prime-power index is therefore a useful read, not an identity between the three tapes. Nothing here strips the normalization or evaluates the higher tournament digits.
