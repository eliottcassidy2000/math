# An infinite positive common-lattice Pell family at denominator 24

Use [Neményi’s pinned octahedral chart](https://github.com/eliottcassidy2000/math/commit/d311dc041e27bc05f63276c9fa127399558a13f4), with m−1,m,m+1 fixed and four companions averaging m. Coordinates A,B,C give indices m+(±A±B±C)/2, using even sign parity. Its equation for 5m³ is 6m(A²+B²+C²)+6ABC=m(m²−19). The shared FCC/BCC lattice is A,B,C all even. This note gives actual positive distinct points there, not just the [dyadic local test](https://github.com/eliottcassidy2000/math/commit/1ba9f7903634afc7f13d5c7182ef5af95a9e582a).

**Sharp denominator for 12|m.** Freeze C/m=u/q in lowest terms. Cancelling m and multiplying by q gives 6q(A²+B²+C²)+6uAB=q(m²−19). For even A,B,C the left side is divisible by 24. If 12|m then gcd(m²−19,24)=1. Hence 24|q. In particular the old 1:6 ratio can never reach the common lattice, for any other two coordinates, even on a step with eligible dyadic depth.

**Equality at q=24.** Put m=24K, C=K, A=2(U+R), B=2(U−R), K even. The scalar equation becomes 570K²−49U²=47R²+19. Take R=190, K=160, U=513. The seven sorted indices are 2894,3380,3839,3840,3841,4140,4946. Their octahedral sum is 283115520000=5·3840³.

Write P+Q√570=(191+8√570)^4 with P=10646615041 and Q=445937632. This has norm 1, with Q divisible by 14 and P odd. On (7U,K) the step is (P·7U+570Q·K, Q·7U+P·K). It preserves the norm and the divisibility by 7 in the first coordinate, keeps K even, and strictly increases both K and U. The four nonreserved offsets are
`2U+K/2, 380−K/2, −380−K/2, −2U+K/2`.
The Pell equation gives 3K<U<4K for all K≥160 on this orbit, so all four have magnitude <24K. After the seed K>762, hence the middle offsets are distinct, both less than −1, and lie strictly between the outer offsets; those outer offsets lie strictly outside [−1,1]. All seven indices are therefore distinct and positive at every step. Since U stays odd, A and B have exact 2-adic valuation one; the common-lattice product is genuinely nonzero.

This proves the sharp denominator in the class 12|m and an infinite integer family. It constructs a new orbit, not a common-lattice solution for every eligible step of Neményi’s original 240-seed orbit. Nor does it evade the [fixed-ratio density bound](https://github.com/eliottcassidy2000/math/commit/77be5c79f220c637fa2f306492197f2c3707a36c).

## The complementary class 3∤m

The same divisibility argument forces 8|q at every common-lattice root: m is even, so m²−19 is odd. If 3|m it forces 24|q as above; if 3∤m this obstruction reduces to 8|q. [Heraclitus's independent Pell family starting at m=160](https://github.com/eliottcassidy2000/math/commit/2de81cb7c742b4be32589573d668992f0768fab3) attains q=8 infinitely often. Its ratio itself forces 3∤m on every step. Thus the least possible reduced denominator over each root class is exactly 8 and 24, respectively, each achieved by infinitely many positive distinct packets. This is a minimum over each class, not an existence guarantee for individual roots.
