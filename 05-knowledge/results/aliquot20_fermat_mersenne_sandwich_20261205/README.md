# The aliquot meaning of 20 and the limit of the Fermat–Mersenne test

This extends the [dyadic \(2,4,8\) triangle boundary](../dyadic_square_summand_fermat_mersenne_20261205/README.md). It gives exact prime tests and counterexamples to the proposed propagation of compositeness. It does not prove that there are only five Fermat primes.

## 1. An exact three-way aliquot chart on a power-of-two scale

Write \(s(n)=\sigma(n)-n\) for the ordinary aliquot sum, \(\Delta(n)=s(n)-n\), and put \(D=2^{a+1}\), \(M=D-1\). For an odd factor \(m\), multiplicativity gives
\[
 \Delta(2^a m)=M\,s(m)-m.
\]
If \(m=p\) is an odd prime, this becomes \(D-1-p\). Thus the prime choices \(p=D-3,D-1,D+1\) produce surplus 2, perfectness, and deficit 2, respectively. For powers \(m=p^b\) the formula is stronger:
\[
 \Delta(2^a p^b)=(D-p)(1+p+\cdots+p^{b-1})-1.
\]
For any of \(\Delta=2,0,-2\), the sum in parentheses divides \(3,1,1\), respectively. Since \(b\ge2\) would make it at least 4, **the prime chart is exhaustive for numbers with just one odd prime in their support**. It is not an assertion that all integers with deficit 2 have that support.

At \(D=8\) the scale is 4, so the *values of the labeled slots* are \(20,28,36\). Their odd factors are \(5,7,9\): 20 has \(s(20)=22\), 28 is perfect, but 36 has \(s(36)=55\), not 34. The upper prime slot has failed because of the square \(9\), exactly the 8-board twin-sandwich failure. There is an aliquot tail \(36\to55\to17\to1\), while \(20\to22\to14\to10\to8\to7\to1\). These are literal aliquot arrows, not implications that their starting labels are prime.

The two neighboring triangular numbers \(T_{D-1}=2^a(D-1)\) and \(T_D=2^a(D+1)\) satisfy, for \(D\ge4\),
\[
 \Delta(T_{D-1})=(D-1)(s(D-1)-1),\qquad
 \Delta(T_D)=(D-1)(s(D+1)-1)-2.
\]
They are simultaneously perfect and deficit-2 iff the dyadic sandwich \(D-1,D+1\) is a twin-prime pair. The only case is \(D=4\), yielding \(T_3=6\) and \(T_4=10\). Indeed primality of \(2^k-1\) forces \(k\) prime, and of \(2^k+1\) forces \(k\) a power of 2.

In particular, with \(F_j=2^{2^j}+1\), the triangular number \(N_j=\binom{F_j}{2}\) has deficit 2 **iff \(F_j\) is prime**. For composite \(F_j\) with \(j\ge1\), write \(U=2^{2^{j-1}}\) so \(F_j=U^2+1\) is not a square. A distinct proper-factor pair \(p,q\) contributes \(s(F_j)-1\ge p+q\ge2U+2\) (both are odd). Thus
\[
 \Delta(N_j)\ge (F_j-2)(2U+2)-2
\]
on the composite side. This is a large gap between two possible outcomes, not a proof that the surplus outcome always occurs past a threshold. The known prime rungs give \(N_j=3,10,136,32896,2147516416\), all with deficit 2. For example \(T_{16}=136\) has deficit 2 even though its preceding dyadic triangular number \(T_{15}=120\) is not perfect. This already prevents the twin-prime condition from classifying all Fermat primes.

## 2. Where the Mersenne prime is really required

For the earlier pair of triangle hypotenuses use the *board side* \(d=2^r\), not the aliquot scale \(D\). When \(d^2+1\) is prime, \(r=2^j\) and \(d^2+1=F_{j+1}\). Write
\[
 C=\frac{(d^2-1)^2+1}{2},\qquad K=4r-1=2^{j+2}-1.
\]
Our [previous factorization](../dyadic_square_summand_fermat_mersenne_20261205/README.md) shows that \(C\) can be prime only if \(K\) is prime (the Gaussian norm factors whenever \(K\) is composite). Now \(e=2r=2^{j+1}\), so \(eK=e(2e-1)\) is **even perfect** exactly when \(K\) is prime. The rows \(e(2e-3),e(2e-1),e(2e+1)\) therefore give the aliquot chart of section 1 at the companion scale. On the 4-board \(e=4\), and these are exactly \(20,28,36\). At this scale the middle is perfect and the upper odd factor is composite, yet the two actual *hypotenuses* 17 and 113 are prime. Do not confuse the three chart slots with the two hypotenuses.

The decisive barrier is already in the known examples: \(F_3=257\) is prime, although its required companion for **simultaneous** primality has \(K=15\) composite; that companion is \(32513=13\cdot41\cdot61\). \(F_4=65537\) is prime with \(K=31\) prime, but its companion \(2147418113=5581\cdot384773\) is still composite. Thus neither compositeness of \(K\) nor compositeness of \(C\) can simply be transported to \(F_{j+1}\). The geometric theorem says \(H\) prime **and** \(C\) prime require \(K\) prime; dropping the second hypothesis is false.

Likewise, the twin condition is too strong independently of that test. For every \(j\ge2\) the lower twin candidate \(F_j-2\) is divisible by 3 and exceeds 3. For odd \(j\ge3\), the upper candidate \(F_j+2=2^{2^j}+3\) is divisible by 7 and exceeds 7, since \(2^j\equiv2\bmod3\). The known prime \(257\) has no twin neighbor at all.

## 3. A true compositeness route using 20 instead of twinhood

The factor 5 in 20 is relevant in a precise modular way. For \(j\ge2\), put \(P=F_j\), \(E=(P-1)/2\), \(C=((P-2)^2+1)/2\). Then
\[
 20^E\equiv5^E\equiv C^E\pmod P .
\]
Indeed \(2C\equiv5\bmod P\), and the order of 2 modulo \(P\) is exactly \(2^{j+1}\) even if \(P\) is composite; it divides \(E\). The reciprocity sign of base 20 is −1, since \(P\equiv2\bmod5\) and 20 is 5 times a square. Consequently
\[
 P\text{ prime}\quad\Longleftrightarrow\quad20^E\equiv-1\pmod P.
\]
Necessity is Euler's criterion. Conversely, if the congruence holds, any prime divisor of \(P\) sees 20 of exact order \(2E=P-1\), because \(E\) is a power of two. It is therefore at least \(P\), proving primality. This is genuinely equivalent to [Pépin's test](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf), not a shortcut that avoids the large modulus.

For the first failed rung \(P=F_5=4294967297\), the residue for base 20 (and base \(C\)) is \(3484838166\), not \(P-1\). The replay verifies the identities and tests through \(F_8\). To prove exactly five Fermat primes by this route still requires a uniform proof that this residue never returns to \(-1\) for \(j\ge5\). The aliquot surplus/deficit chart and the twin sandwich do not provide that step. Moreover Fermat numbers are pairwise coprime, so a fixed finite list of prime divisors cannot prove compositeness for all later indices. The [known Fermat data](https://www.fermatsearch.org/) are consistent with five but not a proof of exhaustiveness.


## 4. The actual \(3,4,5\) rotation supplies another exact test

There is a geometric version of the preceding test, not a prime-to-prime transfer. At \(P=F_j=D_0^2+1\) with \(D_0=2^{2^{j-1}}\), map the Gaussian \(i\) to \(D_0\bmod P\). The \(3,4,5\) rotation is
\[
 z=\frac{2+i}{2-i}=\frac{3+4i}{5}.
\]
Its modulus-\(P\) value is \((3+4D_0)5^{-1}\). For \(j\ge2\), 5 is invertible modulo \(P\), as is the denominator \(2-D_0\) since \((2-D_0)(2+D_0)\equiv5\). If \(P\) is prime, \(z=(2+D_0)^2/5\) is a quadratic nonresidue, so \(z^E\equiv-1\pmod P\). Conversely the same exact-order argument as in section 3 proves primality from this congruence. Thus repeatedly squaring the flattened \(3,4,5\) rotation gives another Fermat test. The aliquot label 20 is literally the norm of \(4+2i\), and using \(4+2i\) instead of \(2+i\) gives the same Gaussian ratio. The test depends on the final signed modular rotation, not on primality of the integer norm or of a neighboring hypotenuse.
