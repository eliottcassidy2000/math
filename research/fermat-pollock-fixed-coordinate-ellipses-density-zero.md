# A finite bank of pinned FCC ellipses misses density one of odd cube roots

In the [pinned FCC tetrahedral chart](fermat-pollock-pinned-cubes-exact-dyadic-ternary-strata.md), fix any finite list of even-coordinate heights w. The odd cube roots m with a representation on that list have natural density zero relative to odd m. The unrestricted Pollock problem and the pinned problem with growing |w| are not settled.

The five shifted indices are m and m+(±u±v±w)/2 with the four even-sign choices. The cube target equation is 3m(u²+v²+w²)+3uvw=m(m²+5). At odd m rename coordinates so that u,v are odd and 8 divides w. Set x=u+v, y=u−v, D=3w²−5 and E=11w²−20. The exact slice equation is

    3(2m+w)x² + 3(2m−w)y² = 4m(m²−D).

Require x,y even with opposite residues modulo 4. With |w| at most sqrt((m²+5)/3) and m≥5, all indices are positive by the [exact inner-shell lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pollock-pinned-fcc-shell-exact-positive-region.md). In particular the signed ellipse is not an approximation to the integral section.

Take a prime l not dividing 6DE with D a square and −E a nonsquare modulo l. On either root m²=D modulo l the negative determinant of the left form is −9E, a nonsquare, so the only zero of the form modulo l is x=y=0. On the l−1 lifts of each root modulo l² where m²−D has valuation one, the right side has valuation exactly one, while the left would be divisible by l². Thus at least 2(l−1) classes modulo l² are excluded. This is the step at which the determinant matters: the mod-l root alone need not obstruct an integer point.

For w nonzero and divisible by 8, D,E are both positive. The quadratic characters for D and −E have values +1 and −1 at −1, respectively, so l=−1 modulo 8DE supplies the required signs. For w=0, use l=7 modulo 20, where D=−5 and −E=20 have signs +1 and −1. The sum of reciprocals of primes in each such class diverges, by the [prime-reciprocal form of Dirichlet's theorem](https://arxiv.org/abs/0808.1408). By CRT the upper density among odd m is bounded by the product of 1−2(l−1)/l² over any finite initial bank of those primes. The product tends to zero. A finite union of such sets still has density zero, so no fixed bound on |w| suffices for a positive-density family.

Checks: for w=0,8,16,24,32, the smallest usable primes are 7,29,23,7,7 respectively. The plane w=0 is the ordinary two-square section u²+v²=(m²+5)/3. It still has infinitely many successes: multiply m+u sqrt(6), initially 1+sqrt(6), successively by 5+2 sqrt(6), and take v=u. The first new root is 17. The known nonplane root 75 has deviations (25,29,16) and indices (110,65,69,56,75). Thus adding finite successful rows is not the required uniform advance: one needs to let the allowed even coordinate grow with m (or unpin the singleton). Brady's [seven-octahedral theorem](https://arxiv.org/abs/1509.04316) uses a different, wider construction and is unaffected.
