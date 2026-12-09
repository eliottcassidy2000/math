# Two meanings of the dyadic sandwich, and why the third clock points to 18

The [old dyadic gate](../simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md)
takes the center literally: centers 2, 4, 8 give (1,3), (3,5), (7,9),
respectively a unit, genuine twins, and a composite prime power. The
[new clock branch](../aliquot_binary_20_41_42_shape_20261209/README.md)
takes the exponent as the address. It has an odd prime slot
q=2^(a+1)-3, n=2^a q, and prime P=2n+1 with ord_P(2)=n.
To test twin primality in that slot, put e=a+1 and center C=2^e-2.
Its two flanks are q and q+2=2^e-1. These centers are not 2,4,8.
The residue signature of C for e odd >=3 is 6 mod 12 and 6 mod 8.

**Theorem.** Along the dyadic exponent subfamily a=2^k, k>=1,
the shifted flanks are twin primes exactly for a=2 or 4. At these
indices the clock test also succeeds. This classification does not
claim that every clock exponent is dyadic.

Proof: primality of 2^e-1 forces e prime. With e=2^k+1 that forces
k=2^j, since any odd factor >1 of k gives an odd-power factorization
of 2^k+1. If j is odd, k=2 mod 3, and 2^k=4 mod 28 (reduce mod
4 and 7). Thus e=5 mod 28, and q=0 mod 29 because 2^5=3 mod 29.
Here q equals 29 only at j=1. If j is even and >=2, k=4 mod 12,
and 2^k=16 mod 52 (reduce mod 4 and 13). Thus e=17 mod 52, and
q=0 mod 53 because 2^17=3 mod 53. The first such q is already
131069=53*2473. The remaining case j=0 gives q=5. In particular,
the two factors 29 and 53 cover the entire higher Fermat-index
branch, whether or not any additional Fermat primes exist.

## The two rails and 18

Keep a third reading q+4, on the other side of the power of two.
The return product is (q+2)(q+4)=2^(2e)-1. The first actual clock
exponents produce:

| a | e | q | q+2 (minus rail) | q+4 (plus rail) | full doubling period 2e |
|---|---|---|---|---|---|
| 2 | 3 | 5 | 7 | 9 | mod 9, no prime |
| 4 | 5 | 29 | 31 | 33 = 3*11 | mod 11 |
| 8 | 9 | 509 | 511 = 7*73 | 513 = 27*19 | mod 19 |

The minus rail can never supply a prime of order 2e because its
orders divide e. The full period on the plus rail is primitive in
the sense of [Birkhoff–Vandiver](https://nonagon.org/ExLibris/sites/default/files/pdf/Integral-Divisors-Birkhoff-Vandiver-1904.pdf):
the base-2 primitive-prime exception is 2e=6. The first row's period
comes from 9, not a new prime. For odd e, the 3-adic exponent on the
plus rail is 1+v3(e), by lifting the exponent, so the 27 at e=9 is
forced. The third row keeps the aliquot/binary clock while losing twin
primality on the shifted flank. Its missing full period reappears
as a prime 19 on the other rail.

At the *ordinary* twin midpoint 18 the primes are 17 and 19.
The doubling orders are 8 and 18 respectively: 2^4=-1 mod 17;
at 19, 2^9=-1 and 2^6=7. The two quadratic characters are (+,-),
opposite the signs (-,+) of any prime flanks of a shifted center
C=2^e-2, e>=3, by the mod-8 law. The earlier Collatz test is the
same mod-19 clock read two ways: E=x/2 and O=(3x+1)/2 modulo 19
satisfy E^6(x)=11x (a rotation of order 3) and O^6(x)=x, since
O(x)+1=11(x+1). This is a formal modular statement, not a claim
that every integer seed admits both physical parity words.

Finally for the entire live-center ray 2*3^j, j>=1, its aliquot
sum is (5*3^j-3)/2. The equality s(2*3^j)=7*3^(j-1) holds
exactly at j=2. Thus 18 is the unique landing into the *matched*
sevenfold row, 18->21; 6 is fixed instead. Also sigma(18)=39
with the decomposition 39=8(1)+4(3)+2(5)+1(9), which is a
separate reading of 39, not an explanation for its occurrence.
The arch over 18 therefore has exact but different readers:
doubling on the two flanks, the ternary depth of the plus rail,
and an aliquot landing on 21. Only the first two come from the
factorization of 2^(2e)-1.

Replay: node replay.js.
