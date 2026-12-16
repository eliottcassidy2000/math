# Finite fibres of the Beal degree-four bridge and the missing mirror lift

Use the [public Beal preprint, §3.1](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=8). The [number ledger](littlewood-beal-prime-order-three-number-ledger.md) identifies the common degree-four bridge with elliptic duplication after projecting x to x². The [joint-image analysis](beal-order-three-number-ledger-and-two-cover-mirror.md) finds three ordinary nodes. The calculation here concerns finite-field rational reads of the **quotient** and of its marked mirror, not the full degree-6 and degree-12 fibres or the spectral-height proof.

For the two base values R and T on the same source coordinate, put W=T+T⁻¹−2. Direct elimination gives
```
W = F(R) = −64R(1−R)²/(1+R)⁴ = −16v(1−v),   v=4R/(1+R)².
```
Work over any finite field F_q of odd order. Let ε=χ(−1) and δ=(1+χ(2))/2. The exact distribution of rational fibre sizes as W varies over P¹(F_q) is:

| size | number of targets |
|---:|---:|
| 1 | 1 (infinity only) |
| 2 | (q−2+ε)/4 + δ |
| 3 | 1 (zero only) |
| 4 | (q−4−ε−4δ)/8 |
| 0 | all other targets |

In particular the image size is (3q+10+ε+2χ(2))/8. The first odd prime allowing a four-element fibre is 11: target W=8 gives R=3,4,5,9. For q=5 and 7 no four-element fibre exists; the growth is controlled by the square classes of −1 and 2, not the prime size alone.

**Count.** Apart from v=0,1,1/2 and the pole, v and 1−v are distinct solutions above W. The quadratic for R over v has discriminant 16(1−v), and equally over 1−v it has discriminant 16v. So the two branches contribute either zero or two R values each. Over v∉{0,1}, the number of v with both v and 1−v square is (q−4−ε)/4, and the number with a specified mixed pair of classes is (q−2+ε)/4. Expand the indicator products using Σχ(v)=0 and Σχ(v(1−v))=−χ(−1). The latter follows by completing the square and using Σχ(x²−a)=−1 for a≠0, proved by counting solutions of (x−y)(x+y)=a. Remove v=1/2 (both square iff δ=1) and divide the regular counts by two for v↔1−v. Over W=−4 there are two R roots iff δ=1. Over W=0 there are 0,1,∞ as distinct R roots; over infinity only R=−1.

## Exact mirror sidecar

For ordinary W≠0,−4,∞, the T quadratic has discriminant W(W+4). On substituting R it is
```
W(W+4) = −256 R · ((1−R)(R²−6R+1)/(1+R)⁴)².
```
Thus a rational R in a generic fibre allows a rational T precisely if **−R is a square**, and the normalized joint function field is F_q(R)(√(−R)). This also explains why generic real points with positive R have no such mirror lift despite giving a real W. At the three finite nodal reports R=1,3±2√2, the plane T polynomial has a repeated rational report over the real field, but the normalized lift still requires √(−R), which is nonreal. The same normalized square-class test works at those addresses over odd finite fields, interpreting the two nodes at 3±2√2 only over fields where they are rational.

Equivalently, for generic W with two v roots, the T discriminant has character εχ(v)χ(1−v), since W(W+4)=−64v(1−v)(1−2v)². Hence:
- Over q≡1 mod 4, every generic four-element R fibre has both T lifts rational, and no generic two-element R fibre does.
- Over q≡3 mod 4, the rule reverses.

Thus at 11 all four R coordinates above 8 are rational, but **neither** original T value is. The first four-element quotient fibre already demonstrates why fibre multiplicity cannot substitute for a common marked lift. This is an exact prime-field control, not a conjecture about the arithmetic sequence of primes. The size counts were also enumerated directly for every odd prime below 1000.
