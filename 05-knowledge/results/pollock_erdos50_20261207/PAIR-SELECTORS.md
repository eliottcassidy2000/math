# Pollock pair geometry: an elliptic local chart and a Pell global selector

## Scope

The [previous local budget](../pollock_platonic_barycentric_space_20261204/README.md) distinguishes congruence coverage from absolute placement. These proofs classify the two-summand prime-power slice, not the unrestricted five-/seven-summand questions. [Brady](https://arxiv.org/abs/1509.04316) proves the seven-octahedral result above \(\exp(10^7)\); the [icosahedral and dodecahedral problems were proved in 2025](https://doi.org/10.1093/imrn/rnaf180).

## Local chart

For an odd prime \(p\ge5\) and \(a\ne0\) put \(f(x)=x^3+ax\) in \(\mathbf F_p\). Write \(N_2(b)=\#\{(x,y):f(x)+f(y)=b\}\) and let \(\chi\) be the quadratic character. For \(b\ne0\), the change
\[
s=x+y,\quad d=x-y,\quad t=1/s,\quad v=d/s
\]
is a bijection to the points with \(t\ne0\) on \(3v^2=4bt^3-4at^2-1\). For \(27b^2+16a^3\ne0\), this is a nonsingular elliptic curve \(E\) with one point at infinity. Removing infinity and the \(1+\chi(-3)\) points at \(t=0\) gives
\[
N_2(b)=p-1-\chi(-3)-a_p(E).
\]
At a nonzero singular \(b\), the right side after dividing by 3 is \((4b/3)(t-2a/3b)^2(t+a/3b)\), so the corresponding count is \(p-1-\chi(-3)-\chi(3a)\). At \(b=0\), separate the \(p\) pairs with \(s=0\) from the conic \(s^2+3d^2=-4a\) with \(s\ne0\); the count is \(2p-1-\chi(-3)-\chi(-3a)\).

For all primes \(p\ge5\), two summands with simple preimages suffice. For completeness Watson's cubic image formula (Brady, Lemma 1) is \((2p+\chi(-3))/3>p/2\). To see this, distinct equal-output ordered pairs total \(p-\chi(-3)-r\) by the conic \(x^2+xy+y^2=-a\) after removing its \(r\) diagonal points; exactly \(r\) output fibres have two distinct preimages, since these are the fibres with a double root. Comparing two- and three-preimage fibres gives the formula. Each output has a simple preimage, since a double root leaves a different third root and a triple root would force \(a=0\). Translate/rescale the tetrahedral and octahedral cubics to this form, then lift one variable. At 2 and 3 respectively use the unit-derivative permutation polynomials \(F(6u)=36u^3-u\) and \(O(3u)=18u^3+u\) for \(F(x)=(x^3-x)/6=T(x-1)\) and \(O(x)=(2x^3+x)/3\); both of these are in fact permutations at *both* 2 and 3. CRT, with index moduli enlarged by the fixed denominators where needed, gives two positive summands modulo every integer. The same local budget for square pyramids is in the [prior proof](../five_to_six_frey_ferrers_20261207/README.md). Modulo 5 one summand does not suffice for any of the three.

## Exact heights and prime powers

Use \(T(n)=n(n+1)(n+2)/6\), \(O(n)=(2n^3+n)/3\), \(P(n)=n(n+1)(2n+1)/6\), allowing zero indices. For two tetrahedrals put \(s=(n+1)+(m+1), d=n-m\). Then
\[
24N=s(s^2+3d^2-4),\quad s\mid6N,\quad |d|\le s-2,\quad d\equiv s\bmod 2.
\]
The divisibility \(s\mid6N\) also follows directly from \(x^3+y^3-x-y\). For two octahedrals put \(s=n+m,d=n-m\):
\[
6N=s(s^2+3d^2+2),\quad s\mid3N,\quad |d|\le s,\quad d\equiv s\bmod2.
\]
For two square pyramids put \(s=n+m+1,d=n-m\):
\[
12N=s(s^2+3d^2-1),\quad s\mid12N,\quad |d|\le s-1,\quad d\equiv s-1\bmod2.
\]
All are reversible tests. In particular the same coordinate that is invertible over the field becomes an absolute divisor over the integers.

* For octahedrals and \(N=p^k\), \(p>36\), write \(s=c p^j\), \(c\mid3\). The bounds \(1/6\le N/s^3\le1\) give \(p^{k-3j}\in[1/6,27]\), so \(k=3j\). With \(X=p^j>1\), \(c=1\) is impossible since even \(O(X)<X^3\) and splitting decreases the sum. With \(c=3\), the lower bound exceeds \(N=X^3\). Thus none occur.
* For tetrahedrals and \(p>36\), \(s\ge4\) (smaller \(s\) gives \(N\le1\)); \(1/36\le N/s^3\le1/6\) gives \(k=3j\) with \(s=cX,\ c\mid6\). The upper bound excludes \(c=1\). For \(c\ge3\), the sharper lower bound \(s^3/24-s/6\) excludes it. Only \(s=2X\) survives; putting \(d=2v\) gives \(3v^2=2X^2+1\).
* For square pyramids and \(p>576\), \(s\ge2\) and \(1/16\le N/s^3\le1/3\) again force \(k=3j\) with \(c\mid12\). The same inequalities exclude \(c=1\) and \(c\ge3\). Now \(s=2X\) gives \(3d^2=2X^2+1\). Its parity is automatically odd and its absolute size satisfies the geometric bound. The tetrahedral geometric bound also holds: \(v\le X-1\) for \(X\ge6\).

Consequently, for \(p>576\), the tetrahedral and square-pyramidal pair spectra **agree on each prime power** and the octahedral pair spectrum is empty there. The identity \(T(2n)=4P(n)\) helps explain why the same cubic appears, but the factor 4 on the output does not by itself imply equality at unchanged targets.

## The remaining Pell index is prime

All positive solutions of \(3v^2-2X^2=1\) satisfy \(3v+X\sqrt6=(3+\sqrt6)(5+2\sqrt6)^i\), \(i\ge0\). Indeed, when \(X\ge3\) multiplying by \(5-2\sqrt6\) gives positive \(v'=5v-4X\) and \(0<X'=5X-6v<X\), by the equation. The only smaller positive solution is \(X=v=1\). Equivalently \((\sqrt3+\sqrt2)^m=v_m\sqrt3+X_m\sqrt2\) for an odd index \(m=2i+1\). The first \(X_m\)'s are \(1,11,109,1079\). If \(m=dr\), with \(d>1\) odd and \(r\) an odd prime, binomial expansion gives the integer \(X_{dr}/X_d\equiv r\bmod X_d^2\), strictly larger than \(r\) since \(3v_d^2=1+2X_d^2\) and \(X_d>1\). If \(X_m=p^j\), then \(p\mid X_d\) and \(p\mid X_m/X_d\); the congruence forces \(p=r\) and valuation exactly 1, a contradiction. Thus \(m\) is prime. For \(p>3\) dividing such \(X_m\), the unit \(5+2\sqrt6\) reduces to order \(m\) in the split/inert norm-one group, so \(m\mid p-(6/p)\). Indeed its \(m\)-th power is 1 by squaring the radical expression; the unit itself is not 1 mod \(p\).

For instance \(m=5\) gives \(X=109,v=89\), and \(109^3=T(197)+T(19)\). Every \(p>36\) with \((3/p)=-1\) fails the tetrahedral two-summand test at every power (reduce the Pell equation mod \(p\)). There are at most \(O(\log Y/\log\log Y)\) prime-power targets up to \(Y\) above the respective prime thresholds that pass either of the two Pell selectors, by exponential growth and the prime-index condition. This is a structural contrast with local coverage, not a proof about five tetrahedrals, six square pyramids, or seven octahedrals.
