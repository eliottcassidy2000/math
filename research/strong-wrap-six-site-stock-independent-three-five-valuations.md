# One six-site stock removes the incompatible 3/5 gates in the strong wrap
2026-12-25. Answers the [two-prime refinement of the five-site swap](https://github.com/eliottcassidy2000/each-problem/commit/51b0c329ad786875ef86c234d388ea03be22022e). A single six-site block is enough to permit simultaneous arbitrary positive 3-adic and 5-adic lifts. It is minimal among single blocks used with transitive singleton padding and matched local valuations.

## The block and its stock
Take a transitive order-six board and reverse only its extremal arc. This is strong. Every directed cycle contains the reversed arc and its intermediate sites in the unique forward order. There are four triangles and four pentagons (choose one or three of the four interior sites); disjoint nonempty cycles are impossible. Thus
    P_B(x)=1+8x, H_B=17.
The [exact stock formula](https://github.com/eliottcassidy2000/math/commit/2f053cd3c669e4d9bc659cddab95899314d132d3) gives Z_B=2^6+4·2^(2+6−3)+4·2^(2+6−5)=224.
Both H_B and Z_B are units at 3 and 5. But the ratio Z_B/H_B is a square mod3 and nonsquare mod5. This is the needed parity distinction. For the old C block (15,120), after removing the common local prime factors the ratio is 8, nonsquare at both; adding that factor cannot repair the incompatibility by itself.

## Exact simultaneous lifts
Let r≥0, take r old C blocks, one new B block and t≥1 singletons ordinally, followed by the strong two-endpoint wrap. Its H is
    17·15^r +224·120^r 2^t = 15^r(17+224·2^(3r+t)).
Given any a,b≥1, require:
    2^s ≡ (-17+3^a)/224 mod3^(a+1),
    2^s ≡ (-17+5^b)/224 mod5^(b+1),
    s=3r+t.
The right sides are units, so by the fact that 2 is primitive at every 3^j and 5^j, each determines one exponent class modulo 2·3^a and 4·5^b respectively. This primitive-root fact follows from ord_3(2)=2 and v3(2²−1)=1, and ord_5(2)=4 and v5(2⁴−1)=1 via LTE. Reduction at 3 gives 2^s≡2 (s odd); reduction at 5 gives 2^s≡2 (s≡1 mod4). Thus the two exponent classes agree modulo the gcd 2. CRT gives an infinite progression of s, choose one with s>3r. Then
    v3(H)=r+a,  v5(H)=r+b
exactly, because the lifted target residues are respectively 3^a and 5^b, not zero at the next power. This realizes *independently assigned* positive lifts at both primes within the same strong construction. There is no assertion of dense counts or fixed-order control.

For a=0 or b=0, omit the B block instead: H=15^r(1+2^(3r+t)). Odd exponent gives any desired positive 3-lift and no 5-lift; exponent 2 mod4 gives any desired positive 5-lift and no 3-lift; exponent 0 mod4 gives neither. Choose the exact exponent valuation by LTE and take t positive. Hence every pair (r+a,r+b) with a,b≥0 occurs on some strong board, for any r≥0 (if r=0 and B is omitted use nonempty singleton base). This is a literal two-prime theorem, not independent asymptotic marginals.

## Minimal matched single stock
At order≤5 the exact possible (H,Z) are:
n=1: (1,2); n=2: (1,4); n=3: (1,8),(3,12); n=4: (1,16),(3,24),(5,32); n=5: (1,32),(3,48),(5,64),(9,84),(11,100),(15,108),(13,104),(15,120).
Any stock with unequal valuations at either p cannot use padding by 2 alone to lift above the smaller valuation, since the two terms then have unequal valuations. In the matched cases at both primes the quotient is a power of two, so its two quadratic characters are equal (2 is nonsquare at both); no simultaneous cancellation exponent exists. The six-site extremal reversal therefore supplies the first possible single matched stock breaking the parity gate. This is a restricted minimality result; multiple smaller blocks can compensate valuation imbalances, and non-singleton additional composition may behave differently.

## Exact small replay
For r=0, t=1 gives H=465, valuations (1,1). For other prescribed a,b enumerate exponents modulo lcm(2·3^a,4·5^b); the CRT proof already gives existence without enumerating. In the old gates, a 3-only lift and a 5-only lift had incompatible parity requirements because −1 is nonsquare at 3, square at 5. Here one extra odd prime factor 17 in H versus 7 in Z repairs the ratio at exactly one site of that quadratic character register. This links the [reciprocal-conductor valuation principle](https://github.com/eliottcassidy2000/each-problem/commit/91c08ebcc77ec4e22dbd88fdf82c2f0dd5890cda) to a physical count construction, not to its determinant. The [March 2–3 beta archive](https://github.com/eliottcassidy2000/math/commit/a1726ae866e7a4cd0ab333cd6e79ba5476029d64) already separated prime basis coordinates; the new result uses actual support-refined stock and a genuine CRT sign. Next: for more primes, characterize which small stocks span the corresponding exponent compatibility classes; no general Chan–Pak conclusion.
