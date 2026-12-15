# A finite search in which the aliquot intercept has to be 60

This complements the [PSL₂ and tetrahedral calculation](https://github.com/eliottcassidy2000/math/blob/2eadadb088bf1c5090341b0dc28bb8c73de223f8/research/sixty-minus-one-twelfth-and-tetrahedral-primitive-strata.md), not by identifying two groups, but by giving a second exact selection rule. The inputs are the [old 20q aliquot lane](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/aliquot_20q_balanced_log_zeta_20261209.md), the divisor-support shapes p, p³, p²qr, and the primitive second-moment trace of a finite phase clock.

Let s(x)=σ(x)−x. Take distinct primes p,q,r and suppose s(p²qr)=p²u, with u coprime to p. Put A=p²+p+1, V=(p+1)q+A, C=p²(q+1), and D=C−V. The first comparison gives p²u=Vr+A(q+1). The reverse comparison s(p²u)=p²qr is equivalent to V s(u)=Du−Cq: substitute r from the first equation into p²qr=A s(u)+(p+1)u and use C=V+D. In particular D must be positive. If a=V/D is an integer, the equation is a s(u)=u−b, b=q(a+1). In the two-distinct-odd-or-even-prime slot u=ℓ₁ℓ₂ this is the exact shifted-product test (ℓ₁−a)(ℓ₂−a)=a(a+1)+b. The original integrality, prime and coprimality constraints must still be enforced.

The entire positive integral slope list is:

| p | q | a | b | shifted product | primitive phase trace at b |
|---|---|---|---|---|---|
| 2 | 5 | 11 | 60 | 192 | 192 |
| 2 | 7 | 7 | 56 | 112 | 192 |
| 2 | 11 | 5 | 66 | 96 | 240 |
| 2 | 19 | 4 | 95 | 115 | 720 |
| 3 | 17 | 1 | 34 | 36 | 72 |

Indeed D=(p²−p−1)q−(p+1). For p=2, q>3 and a=3+16/(q−3); enumerate divisors of 16. For p=3, a=(4q+13)/(5q−4) decreases, q=2 gives 21/6, 5≤q<17 gives strictly between 1 and 2, and q=17 gives 1. For p=5, q≥3 gives a<1 and q=2 gives 43/32. For p≥7 the difference D−V is increasing in q and at q=2 equals p²−6p−6>0.

For m>1 write T(m)=Σ 1/[4 sin²(π j/m)] over 1≤j<m coprime to m. If f(t)=e^(−t)/(1−e^(−t))², then f(t)=t^(−2)−1/12+O(t²). Character orthogonality in f(t)=Σ_{k≥1} k e^(−kt) shows that the sum of f(t−2πij/m) over all j mod m is m²f(mt). For each j≠0 the value at zero is −1/[4 sin²(πj/m)]. Subtract the pole and compare constants: the unrestricted nonzero phase sum is (m²−1)/12. Partition by exact order and invert to get T(m)=J₂(m)/12, where J₂(m)=m²∏_{p|m}(1−p^(−2)). On p, p³, p²qr the primitive numerators are p²−1, p⁴(p²−1), and p²(p²−1)(q²−1)(r²−1), respectively. In this complete five-row carrier search, equating the primitive phase trace with the aliquot shifted product selects exactly b=60. This is an equality between two independently defined readouts, not a claim that the phase test proves that an aliquot mate exists.

The finite part −1/12 is literal here, not a convergent sum of the positive integers. In the binary icosahedral group 60 instead occurs as a period: lifting the rotation orders 2,3,5 gives orders 4,6,10, whose least common multiple is 60. There is no element of order 60. The cyclic trace above is not a character sum over that binary group.
