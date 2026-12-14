# Sharp Schur routes on the entire 7–73 power grid

**Theorem.** Let the terminal gcd in the odd reflection-clock model be g=7^t·73^u, t,u≥0. For either hop cap 3 or 4, the exact route count is
[
(m+1)/2-\left\lceil (2t+8u+48tu)/6\right\rceil .
]
In fact the Schur packing covers all but O mod 3 odd orbits, where O=2t+8u+48tu. No base prime has a perfect unit-stratum matching here: the two pure unit quotients have sizes 2 and 8. A perfect all-strata packing occurs exactly when t+u≡0 mod 3.

## Inheritance

The [route bounds and marked reserve](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) give a gain of one per disjoint Schur triple and an upper bound of floor(O/3) on the gain. [Same-kernel mixed lifting](https://github.com/eliottcassidy2000/math/commit/1ab02759b9397772385581746e1c7b3b43b4c429) covers a whole lifted stratum; its argument works as written from a composite base d0, since a unit sum lifts at primes already dividing d0 and the new primes are odd. [The cube-root atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe) motivates small translates in the quotient. [The independent 511 computation](https://github.com/eliottcassidy2000/math/commit/091c29fd9ec6207a6bf38ce9dc0990116e20bf13) already establishes the (1,1) value; here two additional local trades take care of the other nontrivial residues of the exponent pair. The [shared-phase Slack prompt](https://app.slack.com/archives/C0CR5PHT4LR/p1797234104748969) supplies a second, cubic-character description of the unit packing.

## 1. Mixed strata: a reusable translated packet

ord_7(2)=3 and ord_73(2)=9. The initial valuations are one, since 2^3−1=7 and 2^9−1=7·73. Hence the local orders are 3·7^(i−1) and 9·73^(j−1). For i,j≥1 their gcd is exactly 3, so the mixed quotient has size 48; the pure sizes are 2 and 8 at every exponent.

At 511, define the additive cubic color log_3(x mod 7)+2 log_5(x mod 73) modulo 3; the bases are primitive roots (verify 3^3≠1, 3^2≠1 mod 7 and 5^36≠1, 5^24≠1 mod 73). The logs of 2 are 2 and 8, so color factors through the doubling quotient. The seed 1+9=10 has colors 0,2,1. Multiplying by each zero-color orbit fills the mixed stratum exactly once. For a quick direct replay the sixteen kernel representatives are
```
1 11 19 27 43 45 75 79 83 93 107 109 117 123 125 255
```
Use the same-kernel lift at all mixed strata above 511. In this family reduction of the mixed quotient to the base is even a bijection. We will only edit the seed packet in the *bottom subgroup of additive order 511*, not at any other stratum.

## 2. Pure rails: transport any chosen orbit down

Write a representative from order p^i as the embedded unit a in Z/p^i, and let c be any unit from order p^j, j<i. Then a+(p^(i−j)c−a)=p^(i−j)c. The two high entries represent opposite doubling orbits: their reductions mod p are opposite, and Q_(p^i)→Q_p is bijective by immediate order growth. They are distinct because the order of 2 is odd. Thus **each unused antipodal pair in a high layer buys any single marked lower orbit**. Arbitrary choices of targets work independently.

Group the pure exponent layers in blocks of three, reserving r=t mod 3 and s=u mod 3 **at the bottom**. In each block half of each higher layer's vertices can be paired with their opposites, so the two higher layers buy precisely all orbits of the lowest one. This packs the whole block. The bottom of the 7 rail has 0,2,4 orbits and can pack 0,0,1 triples respectively. For r=2 its top pair buys whichever of the two lower orbits we choose. At 73 the bottom has 0,8,16 orbits and can pack 0,2,5 triples: in the s=2 case the four high pairs buy four lower orbits; one triple packs three of the others, leaving any designated low orbit that sits outside that triple. The certificates below witness every specific choice used.

## 3. The complete bottom-radius table

All displayed entries are in Z/511, embedded in Z/g by multiplication by g/511 when both rails are present. An entry (a,b,c) means a+b=c mod 511. Multiplying the high pair construction into Z/g uses the natural additive subgroup embedding, so it preserves the bottom residue anchors.

- (r,s)=(1,1): remove the mixed (1,9,10); use (1,20,21), (7,63,70), (9,210,219), (91,350,441). This covers its three unit orbits and nine of the ten pure orbits; the only unused orbit has representative 73.
- (1,2): reserve lower representatives 73,219 (both 7-orbits) and 7 (a 73-orbit). At order 73 use (21,70,91); its remaining four lower orbits 63,77,119,175 are bought by the four antipodal pairs at order 73^2. Replace (1,9,10) by (1,72,73), (5,219,224). Those use exactly the three mixed and three reserved pure orbits.
- (2,1): reserve 73 in the 7-stratum, buying 219 with the high 7 pair. At order 73 use (21,105,126), (91,350,441), leaving 7 and 35. Replace (1,9,10) by (1,35,36), (7,73,80).
- (2,2): the pure optima already leave just two orbits jointly, so no mixed trade is needed. Use the pure 7 construction and the pure 73 construction from (1,2).
- If r=0 or s=0, the other rail's leftover is already less than three; no mixed trade is needed. For a single pure 73 layer the two pure triples from (2,1) suffice (if 7 is absent, divide their representatives by 7 to work in Z/73).

For replay, assign each nonzero representative the least residue among its powers-of-two translates modulo 511. The two replacement triples in each of (1,2) and (2,1) have exactly the index set of the removed unit triple plus the indicated reserved pure indices. Their listed pure triples and targets partition the rest of the intended pure stratum. This was checked by direct enumeration of the 58 base orbits. The first row leaves 1 orbit; the second and third none; the fourth 2. All cases therefore attain floor(O/3). The upper bound then gives the stated exact route count. In particular the three rows of local certificates suffice at arbitrarily large exponents.

The construction also remains sharp if we adjoin powers of any primes different from 7 and 73 having perfect base matchings: each new odd-order stratum contains a good prime and contributes a multiple of six to O. Even-order primes can also be adjoined, since their strata are not odd. This is a reflection-clock packing result, not a global Satake or prime-distribution claim.
