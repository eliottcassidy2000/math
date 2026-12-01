# The three exact arithmetic roles of 15, 112 and 113

## Two neighboring integers determine the whole triangle

**PROVED.** Positive Euclid parameters \((m,n)=(8,7)\) give
\[
 (m^2-n^2,2mn,m^2+n^2)=(15,112,113),\qquad (8+7i)^2=15+112i .
\]
The difference between the last two sides is \((m-n)^2=1\). Conversely every positive integer triangle with the hypotenuse one greater than its even leg has the form \((a,(a^2-1)/2,(a^2+1)/2)\) for an odd \(a\ge3\), by factoring the difference of the two squares. Every member is primitive. For this one the inradius is 7, the semiperimeter is 120, and hence the area is 840. The two half-angle tangents are \(7/8\) and \(1/15\). The numerator and denominator 7 and 8 also yield the neighboring masses \(7/15,8/15\) of the project's order-four tournament guard calculation. There the fractions are actual spectral data; the consecutive Euclid parameters give the map to the triangle. [Native conductance calculation, §5](../native_guard_moves_farey_20261023/farey/FAREY_MASSES_AND_NATIVE_CONDUCTANCE.md)

The four primitive triples containing any of the three specified integers as a side, up to interchanging legs, are
\[
 (8,15,17),\quad(15,112,113),\quad(112,3135,3137),\quad(113,6384,6385).
\]
For an odd leg \(a\), its positive coprime factor splits \((m+n)(m-n)=a\) parametrize the possibilities. The splits for 15 are \(15\cdot1,5\cdot3\); for 113 the only split is \(113\cdot1\). For even leg 112 the coprime parameter splits of \(mn=56\) are \(56\cdot1,8\cdot7\). A primitive hypotenuse is odd and is divisible by no prime congruent to 3 modulo 4. This excludes 112 and 15. Checking sums of two positive squares at 113 gives just \(8^2+7^2\). The project's twin-prime and Conway encodings use the distinction between the two factor splits at 15. Another prior classification fixes the different observable \(b+c=225\) and obtains four primitive triangles. [Twin-prime tree, §5](../twin_pythagorean_124_20261026/tree/RESULT.md) · [Conway prime chart](../residue_290_transport_20261102/machines/RESULT.md) · [Semicircle classification, §1](../collatz_mod6_20260917_pythagorean_semicircle.md)

## The earlier square-sum biclique records Diophantus's three triangles

**CITED and directly verified.** In Book V of the *Arithmetica*, the second lemma preceding problem 7 constructs three integer right triangles of equal area from the Euclid pairs \((7,3),(7,5),(8,7)\). The identity \(3^2+3\cdot5+5^2=7^2\) forces the equality. Generally, if \(m^2=u^2+uv+v^2\) and \(k=u+v\), the Euclid pairs \((m,u),(m,v),(k,m)\) have common area \(muvk\), by substitution into the area formula. Here \(7\cdot3\cdot5\cdot8=840\). The three normalized triangles below are exactly Diophantus's examples at half scale. Halbeisen and Hungerbühler prove rank at least two for the resulting curve when the three input integers are pairwise coprime and \(m\) is a product of distinct primes congruent to 1 modulo 6. Their theorem applies here, and the change of variables \((X,Y)\mapsto(4X,8Y)\) identifies \(E_{210}\) with \(E_{840}\). [Diophantus, *Arithmetica*, Book V, lemmas to problem 7, Heath translation](https://cs.uwaterloo.ca/~cbruni/CO480Resources/references/CO480MayAug2017/arithmetica.pdf#page=216) · [Halbeisen and Hungerbühler, Theorem 3](https://people-new.math.ethz.ch/~halorenz/publications/pdf/carrollgruent.pdf)

**PROVED.** In the earlier construction the anchors are \(3,3363,6723\), with gap \(3360=4^2\cdot210\). Their entire common neighborhood in the positive integer square-sum graph consists of the three leaves below. For roots \(x,y,z\) in row order, the three squares have gap 3360. The corresponding triangle \(((z-x)/4,(z+x)/4,y/2)\) has area 210. [Original integer example and rational construction](../cullen_woodall_rank_three_20261130/CARRIER.md)

| Leaf | Roots \(x,y,z\) | Area-210 triangle \((a,b,c)\) | Point on \(E_{210}\) |
|---:|---|---|---|
| 1 | 2, 58, 82 | 20, 21, 29 | \((490,9800)\) |
| 2113 | 46, 74, 94 | 12, 35, 37 | \((294,3528)\) |
| 9406 | 97, 113, 127 | \(15/2,56,113/2\) | \((240,1800)\) |

Here \(E_D\) is \(Y^2=X^3-D^2X\), and the triangle map is \(X=D(a+c)/b,\ Y=2DX/b\). Substitution verifies it from \(a^2+b^2=c^2,\ ab=2D\). The abscissa of the double of this point is \(c^2/4\). The three listed points lie on the single line \(Y=32X-5880\), as the factorization shows:
\[
 X^3-44100X-(32X-5880)^2=(X-240)(X-294)(X-490).
\]
Thus their sum in the elliptic group is zero. The third row is literally the negative of the sum of the points given by the other two rows. The legs of the user's triangle can also be recovered without elliptic coordinates as \((127-97)/2\) and \((127+97)/2\).

For completeness of the integer claim, factor \((y-x)(y+x)=3360\). For each positive divisor \(u\le\sqrt{3360}\), take \(v=3360/u\) with the same parity; test whether \(((u+v)/2)^2+3360\) is a square. Exactly the displayed three rows give positive leaves. Direct divisor enumeration of \(ab=1680\) likewise gives exactly three integer right triangles of area 840, obtained by doubling the normalized rows. The original triangle is the unique primitive one among them.

**Rank and independence.** Translating the second and first listed points by the rational two-torsion point \((0,0)\) gives respectively \(P=(-150,1800)\) and \(Q=(-90,1800)\). Their horizontal chord meets the curve a third time at \(R=(240,1800)\). The torsion over \(\mathbb Q\) consists of \(O,(0,0),(210,0),(-210,0)\): good reductions at 11 and 19 have 12 and 20 points, respectively, giving the matching upper bound by reduction of prime-to-characteristic torsion. The standard two-isogeny descent map sends finite points of nonzero abscissa to the squareclass of their abscissa, sends \(O\) to 1 and \((0,0)\) to the class of \(-44100\). Torsion therefore gives only the four classes \(1,-1,210,-210\). The classes of \(P,Q,P+Q\) are \(-6,-10,15\). This proves independence modulo torsion: a nonzero relation in the free quotient can be divided down to one with an odd coefficient, and its squareclass would have to come from torsion. [Congruent number curves and descent](https://people-new.math.ethz.ch/~halorenz/publications/pdf/carrollgruent.pdf)

**VERIFIED with PARI/GP.** The following exact descent gives coincident lower and upper rank bounds, both 2. The last component certifies two independent points. [PARI reference, ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

```gp
E = ellinit([0,0,0,-44100,0]);
ellrank(E)
\\ [2, 2, 0, [[-150, 1800], [-90, 1800]]]
```

**PROVED with the verified rank bound.** In fact \(P,Q\) generate the whole free quotient. Write \(t=X/210=u/v\) in lowest terms and put \(h=\log\max(|u|,v)\), with \(h(O)=0\). The normalized duplication formula gives the projective pair
\[
 [(u^2+v^2)^2:4uv(u^2-v^2)].
\]
The numerator is at least the absolute denominator since their difference with either sign is \((u^2-v^2\pm2uv)^2\). A common odd prime would divide both \(u^2+v^2\) and \(uv(u^2-v^2)\), contradicting coprimality. If both entries \(u,v\) are odd the gcd is 4, and otherwise it is 1. The unreduced numerator lies between \(\max(|u|,v)^4\) and \(4\max(|u|,v)^4\), giving \(\lvert h(2S)-4h(S)\rvert\le\log4\). Let \(H(S)=\lim_{j\to\infty}4^{-j}h(2^j S)\). Telescoping gives \(\lvert H-h\rvert\le (\log4)/3\). The height from \(X/210\) differs by a bounded amount from the usual \(X\)-height, so this limit is the canonical quadratic form in the normalization using the full logarithmic \(X\)-height. [Silverman, canonical-height theorem](https://www.math.brown.edu/johsilve/Presentations/WyomingEllipticCurve.pdf#page=80)

Since the free rank is two, subtract integer multiples of \(P,Q\) from any point until its coordinates in their real span lie in \([-1/2,1/2]^2\). The convex quadratic form \(H\) attains its maximum on this parallelogram at one of the corners. The abscissae divided by 210 of \(P+Q,P-Q\) are \(8/7,128/7\), respectively. The representative \(S\) thus satisfies
\[
 h(S)\le \tfrac14\big(\log128+\tfrac13\log4\big)+\tfrac13\log4
 =\tfrac{31}{12}\log2<\log6.
\]
Among coprime \(|u|\le5,\ 1\le v\le5\), a point exists precisely when \(210uv(u^2-v^2)\) is a nonnegative square, since \(Y^2=210^3u(u^2-v^2)/v^3\). Direct enumeration gives \(t=-1,0,1,-2/5,5/2\). The first three yield torsion. Translating \(Q\) by \((210,0)\) takes \(t=-3/7\) to \((t+1)/(t-1)=-2/5\), and a further translation by \((0,0)\) takes it to \(-1/t=5/2\). Both signs of the ordinates therefore belong to \(\langle P,Q,E[2]\rangle\). All cosets have been exhausted, proving the basis claim.

## A fourth leaf, and the first square dilation that admits it

**FINITE-EXACT minimality and explicit construction.** Scale the three fixed integer anchors by \(t^2\), for a positive integer \(t\). For \(1\le t<132\), their positive integer common neighbors remain exactly the three old leaves times \(t^2\). At \(t=132\) there is exactly one additional common neighbor, \(211446577\), whose three sums have roots \(14543,16433,18127\). The seven sites form an induced \(K_{3,4}\). To replay minimality, repeat the preceding divisor test for each gap \(3360t^2\), retaining only \(((v-u)/2)^2-3t^2>0\). Checking the six leaf pairs and three anchor pairs establishes inducedness. The scale is minimal for these anchors under integer square dilations.

For this fourth row, normalize the triangle as \(((z-x)/(4t),(z+x)/(4t),y/(2t))\). This gives \((224/33,495/8,16433/264)\). Its point is
\[
 \left(\frac{28350}{121},\frac{2116800}{1331}\right)=Q-P+(210,0).
\]
Thus the two different chords through representatives of the old points produce the third and fourth leaves. The number of *equally spaced anchors* stays three; a fourth equally spaced anchor would demand four squares in arithmetic progression.

## A dyadic mirror and a wheel of length 112

**PROVED.** Modulo 113, \(2^7=128\equiv15\), so \(2^{14}\equiv15^2\equiv-1\). Hence the order of 2 is 28: it divides 28 and does not divide 14, and the only other possible divisor, 4, is excluded by \(2^4=16\). Over the integers,
\[
 2^{14}+1=113\cdot145=5\cdot29\cdot113.
\]
The two factors are the neighboring hypotenuses \(8^2+7^2\) and \(8^2+9^2\). They give \((15,112,113)\) and \((17,144,145)\) by Euclid's construction. For a general central parameter \(m\) the identity is \((2m^2-2m+1)(2m^2+2m+1)=4m^4+1\). Here \(m=2^3\) makes the right side dyadic. The Mersenne prime \(127=2^7-1\) also appears in the third root row above.

In the project's base-two covering problem, each prime \(p\mid 2^{112}-1\) is allowed a single exponent residue modulo \(\operatorname{ord}_p(2)\). **The prime 113 is indispensable in every such cover of period 112.** The complete prime factorization of \(2^{112}-1\) is squarefree. Its four primes of power-of-two order are \(3,5,17,257\), of orders \(2,4,8,16\). They cover at most \(8+4+2+1=15\) residues modulo 16. Over an uncovered residue are seven lifts modulo 112. Each other prime can cover at most one of those lifts, since its order has odd part 7. There are exactly seven such primes:
\[
 (p,\operatorname{ord}_p 2)=(127,7),(43,14),(29,28),(113,28),
 (15790321,56),(5153,112),(54410972897,112).
\]
All seven are therefore necessary, including 113. For sufficiency the four dyadic classes \(1\bmod2,2\bmod4,4\bmod8,8\bmod16\) leave exactly the seven multiples of 16; assign each to a different one of the seven primes. The Chinese remainder theorem supplies a coefficient realizing the chosen exponent classes for \(k2^n+1\) or separately for \(k2^n-1\). Here 15 counts covered residues, 112 is the period, and 113 is an unavoidable prime, all in one construction. [THM-5254, Zsigmondy wheels and least period 112](../../../01-canon/theorems/THM-5254-zsigmondy-wheels-covering-periods-for-k-2-n-plus-minus-1-reduce-to-the-odd-part-least-periods-24-80-112-the-classical-covering-sets-are-full-wheels-and-the-riesel-primes-meet-24-only-through-von-staudt-clausen.md)

Run `python3 arithmetic.py` in this directory for the divisor enumerations, chord laws, graph checks, prime factorization and multiplicative orders.
