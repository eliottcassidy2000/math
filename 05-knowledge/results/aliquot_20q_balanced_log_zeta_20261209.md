# The 20q aliquot lane and the balanced four-layer log-zeta filter

**PROVED:** exact branch restrictions for amicability on the \(20q\) lane, complete classification when the partner's odd part has at most two prime factors counted with multiplicity, and a one-sided logarithmic prime test equivalent to ordinary RH. **OPEN here:** higher odd-part factorizations on that aliquot lane, and an independent proof of the sign.

**Inheritance.** The [balanced-divisor/decimal hostile pair](https://github.com/eliottcassidy2000/math/commit/e845adbd87) already records the different digit-square basins of 220 and 820 and their identical \(F,U,S\). The [classical fixed-kernel amicable certificate](https://github.com/eliottcassidy2000/math/commit/b43143a945) covers the \(4pq,4r\) case, and the [aliquot square-sum sidecar](https://github.com/eliottcassidy2000/math/commit/8f2d237456) explains why the kernel 20 has both \(s(20)=22\) and \(\sigma(20)=42\), rather than treating equal labels as the same read. The [logarithmic linearizer](https://github.com/eliottcassidy2000/math/commit/2eaed2b8b6), the [marked prime-power ledger](https://github.com/eliottcassidy2000/math/commit/e35b03017e), and [the integrated prime-counting sign](https://github.com/eliottcassidy2000/math/commit/a62affae4) supply the Mellin coordinate. The new bridge is the common kernel plus a uniquely specified two-moment normalization, not a claim that aliquot cycles imply an analytic zero theorem.

## 1. 220 and 820: same support ledger, different 2-adic branch

For a prime \(q\notin\{2,5\}\) set \(N=20q\). Then
\[
 (F,U,S)=(10,3,7),\quad \tau(N)=12,\qquad
 \sigma(N)=42(q+1),\quad s(N)=22q+42=2(11q+21).
\]
The first formula counts proper-divisor labels; the last weighs their values. If \(q=11\), the candidate mate is \(284=4\cdot71\), and \(\sigma(284)=504=\sigma(220)\); hence \(220\leftrightarrow284\). If \(q=41\), it is \(944=16\cdot59\). Then \(\sigma(944)=1860\), giving \(820\to944\to916\), not a return to 820. This differs from the digit map in a second way: the decimal paths from 220 and 820 lead to the nontrivial 8-cycle and to 1, respectively, but the digit paths are not the aliquot paths.

There is an exact obstruction behind the example. Write \(s(N)=du\), \(d=2^\alpha\), \(u\) odd, so \(d\ge4\). If \(u=1\), \(\sigma(du)\) is odd, impossible for an amicable mate of \(N\). Otherwise \(\sigma(u)\ge u+1\), and equality of divisor sums forces
\[
 (22-2d)q\ \ge\ 2d^2+41d-42.
\]
So \(d\ge16\) is impossible for **every** \(q\), without a computation cutoff. If \(d=8\), then \(q\ge69\), and \(15\mid42(q+1)\) forces \(q\equiv4\bmod5\). Thus \(5\mid u=(11q+21)/4\), \(u>5\), and \(\sigma(u)\ge u+u/5+1\). But the required ratio \(\sigma(u)/u=56(q+1)/(5(11q+21))<56/55\) is smaller. Hence an amicable partner on this lane must have \(d=4\).

Writing \(u=(11q+21)/2\), the remaining necessary and sufficient equation for a return is
\[
 11\sigma(u)=12u-60,\qquad\text{equivalently}\qquad 11s(u)=u-60.
\]
It excludes every prime divisor of \(u\) at most 11: otherwise \(s(u)\ge u/11\) for composite \(u\) (and a small prime \(u\) fails the equation directly). A prime \(u\) gives \(u=71\), hence \(q=11\). A prime-square \(u\) is impossible by parity since \(\sigma(u)\) is odd and \(6(q+1)\) is even. For distinct prime factors \(u=ab\), the equation becomes
\[
 (a-11)(b-11)=192.
\]
The even factor pairs of 192 are \((2,96),(4,48),(6,32),(8,24),(12,16)\). Only the first and third give two primes after adding 11, namely \((13,107)\) and \((17,43)\). They give \(q=251\) and \(q=131\), and hence \(5020\leftrightarrow5564\) and \(2620\leftrightarrow2924\). This completes the classification for \(\Omega(u)\le2\), not for all \(q\).

## 2. Why the four weights fit the same kernel

These numbers can be written
\[
 (1,-10,21,-12)=(1,-F,\sigma(20)/2,-\tau)=(1,1-11,\,2\cdot11-1,\,-(11+1)).
\]
This is a typed identity on the \(20q\) lane, not a rule assigning aliquot values to every divisor profile. More intrinsically take \(c=(1,-F,c_3,-\tau)\), require \(\sum c_j=0\), and use \(\tau=F+2\). Then \(c_3=F+\tau-1\), and
\[
 \sum_{j=1}^4 c_j/j=(10-F)/12 .
\]
Thus this normalization selects \(F=10\) exactly. It selects a divisor-count value, not the factorization by itself; the inherited \(F=U+S\) classification identifies \(p^2qr\) within the balanced class. In local Euler-factor coordinates it means that the weighted first four prime-power slots are
\[
 Q(x)=x-5x^2+7x^3-3x^4=x(1-x)^2(1-3x).
\]
The reciprocal-weight cancellation gives \(Q(1)=0\), the ordinary-weight cancellation gives \(Q'(1)=0\). It does not mean that the first four terms of an unweighted \(\log\zeta\) factor cancel, or that \(\log\zeta\) itself vanishes at any particular positive real argument.

## 3. A zeta combination with an enlarged, explicit square-prime bias

A distinct global use of the same weights is
\[
 L_*(s)=\log\zeta(s)-5\log\zeta(2s)+7\log\zeta(3s)-3\log\zeta(4s)\qquad(\Re s>1).
\]
When expanded over actual prime powers \(p^m\), the coefficient is
\[
 a_m=\frac{1-10[2\mid m]+21[3\mid m]-12[4\mid m]}{m}.
\]
The first prime coefficient is 1 and the square coefficient is \(-9/2\); the last three logarithms are analytic on \(\Re s>1/2\). In a local analytic branch near \(s=0\), the same two normalizations cancel the global constant and linear Taylor coefficients (all four arguments share the same branch near \(\zeta(0)\)). This is separate from evaluating \(Q(x)\) at one fixed prime parameter.

There is a literal reciprocal fold in this **global combination's local quotient**. At \(x=p^{-s}\) its exponentiated local factor simplifies to
\[
 R(x)=\frac{(1-x^2)^5(1-x^4)^3}{(1-x)(1-x^3)^7}
     =\frac{(1+x)^8(1+x^2)^3}{(1+x+x^2)^7}.
\]
It extends through \(x=1\), is invariant under \(x\mapsto1/x\), and has \(R(1)=2^{11}/3^7\) and \(R'(1)=0\). With the same reciprocal coordinate as the quartic, \(y=x+x^{-1}\), it becomes \(y^3(y+2)^4/(y+1)^7\). Its logarithmic derivative in \(y\) is \((6-y)/(y(y+1)(y+2))\). Thus for \(y\ge2\) it rises from \(2^{11}/3^7<1\) to its sole maximum at 6, then decreases to 1 from above. There is exactly one crossing of 1 on \(x\in(0,1)\). This is an exact local geometry, not a sign assertion for the infinite Euler product at the critical line.

Let \(\operatorname{Li}_2(x)=\int_2^x du/\log u\), \(B(X)=\int_2^X(\pi(u)-\operatorname{Li}_2(u))\,du\), and
\[
 B_*(X)=\int_2^X\left[\sum_{p^m\le u}a_m-\operatorname{Li}_2(u)\right]du .
\]
By PNT and partial summation, the square coefficient contributes \(-6X^{3/2}/\log X+o(X^{3/2}/\log X)\): integrate \((-9/2)\pi(\sqrt u)\). All higher powers cost \(O(X^{4/3}\log X)\), even with the crude bound \(|a_m|\le44/m\). Thus on [verified ordinary RH](https://math.mit.edu/~drew/shortgrh/), the inherited integrated prime bound gives
\[
 B_*(X)\le-\bigl(6+2/3-C-o(1)\bigr)X^{3/2}/\log X,\qquad
 C=2+\gamma_E-\log(4\pi).
\]
Conversely, eventual nonpositivity of \(B_*\) implies RH by the same one-sided Mellin/Landau argument as for \(B\). Its transform has the integrated kernel \(1/[s(s+1)]\) times \(L_*(s)-\int_2^\infty u^{-s}du/\log u\). The real logarithmic singularity at 1 cancels; to the right of \(1/2\) a zero of \(\zeta(s)\) still produces nonremovable logarithmic monodromy. The extra three factors are holomorphic there and cannot remove it. The amplified bias gives a wider eventual margin from the known RH input, but it is not a proof by divisor balance or digit cycles.
