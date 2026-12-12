# The 89-site difference tape and Golay's 23 cells meet in one literal clock

The [Fibonacci ring](https://github.com/eliottcassidy2000/math/commit/b3973b303feae2a3a99054d3898c1b4aa351e25e) and the [Golay centroid fibers of size 89](https://github.com/eliottcassidy2000/math/commit/5a592d43818132ba1ba9b0f6470f868dd594ac76) are not the same partition. They do, however, live in the same marked finite-field clock, and their exact overlap is a Paley matrix with a small integral obstruction.

## Eight literal copies of the nonzero syndrome clock

The recurrent binary difference space on a ring of 89 sites is its 88-dimensional even-parity space. Over F₂ the polynomial (X^89+1)/(X+1) splits into eight degree-11 factors, since 2 has order 11 modulo 89. In each direct factor the difference operator acts by multiplication by 1+α^j, where α has order 89, and j runs over 1,3,5,9,11,13,19,33 up to powers of 2.

Use the same F_(2^11) as the binary Golay decoder: ζ is the class of Z for
```
Z^11+Z^9+Z^7+Z^6+Z^5+Z+1.
```
Here ζ has order 23 and g=1+ζ is primitive (test the two prime divisors 23 and 89 of 2047). Set α=g^23. Exact multiplication gives the following exponents:

| j | log_ζ((1+α^j)^89) | log_α((1+α^j)^23) |
|---:|---:|---:|
| 1 | 10 | 7 |
| 3 | 14 | 80 |
| 5 | 7 | 17 |
| 9 | 20 | 34 |
| 11 | 7 | 87 |
| 13 | 1 | 87 |
| 19 | 6 | 36 |
| 33 | 19 | 57 |

Both columns are everywhere nonzero. Therefore each sector's nonzero points form one cycle of length 2047, and **every nonzero recurrent tape on the 89-ring has least period 2047**. The 89-step operator in each sector is an actual Golay cyclic coordinate shift by the first-column exponent, and the 23-step operator gives the order-89 field subgroup. This identifies operator actions, not just a common cardinality.

## The two partitions are different, with an exact Paley overlap

For a nonzero syndrome s=Σ_(a∈A) ζ^a of its unique error support |A|≤3, compare:
- c(s), the support centroid Σa/|A| mod 23;
- m(s), the multiplicative orbit label 15 log_ζ(s^89) mod 23, where 15 inverts 89 modulo 23. These are the orbits of the 23-step ring operator on a sector.

Both labels increase by k under multiplying by ζ^k, and both double under squaring s. Thus their overlap matrix on the 23 labels depends only on whether m−c is zero, a square, or a nonsquare. The following center-zero representatives give the needed counts:

| Error orbit representative | m−c |
|---|---:|
| {0} | 0 |
| {1,22} | 10 |
| {0,1,22} | 10 |
| {1,2,20} | 6 |
| {1,3,19} | 8 |
| {1,4,18} | 5 |
| {1,5,17} | 11 |
| {1,7,15} | 22 |
| {5,7,11} | 1 |

The pair orbit is nonsquare, and the seven triple orbits split three square and four nonsquare. Since 2 generates the eleven nonzero squares modulo 23, each such orbit gives one syndrome in each offset of its type. Writing A for the Paley(23) adjacency with c→m when m−c is a nonzero square, the overlap matrix is therefore
```
M = I + 3A + 5A^T.
```
In particular **only the singleton in each fiber aligns at its named centroid**; the other 88 spread over both sides. The entire matrix remembers the orientation: 3 versus 5 distinguishes it. Using the Paley character correlation (or multiplying A with its transpose),
```
M M^T = 32 I + 343 J.
```
Thus the nonconstant singular values are all √32, the constant singular value is 89, and the exact determinant is 89·2^55. The field observation and the geometric centroid observation are not interchangeable, despite their equal fiber sizes and the common 23-step symmetry.

There is also an integral difference: the Smith factors of M are 1, eleven copies of 2, ten copies of 16, and 16·89. Indeed on the 2-adic sum-zero space, A satisfies A²+A+6I=0 and the two roots separate modulo 2, in rank-eleven summands. The two eigenvalues of −2I−A have valuations 0 and 3, as their product is 8 and one is odd. Here M acts as twice −2I−A. The constant mode gives the odd eigenvalue 89. At 89 the sum-zero space is invertible by the Gram identity, while the constant mode supplies the single factor 89. No other prime divides the determinant.

This is a finite-field comparison for the binary layer of the difference tape. It does not say that a prime-started Gilbreath row produces Golay errors, or that the 55+34 split is respected by the centroid map.
