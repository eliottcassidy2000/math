# A two-sevenths splitting certificate for Fermat primality

[Euler's upward address](https://app.slack.com/archives/C0CR5PHT4LR/p1796878122959949) reads \(v_2(p-1)\) as the number of split binary steps above a selected Fermat prime divisor. A finite budget shared by *all* selected divisors is enough for primality. For a Fermat number the carry relation improves the generic cube-root scale to a two-sevenths scale.

Let \(n\ge1\), \(M=2^n\), \(N=F_n=2^M+1\). Put
\[
E=\max\bigl(n+1,\lceil(2M+2)/7\rceil\bigr).
\]
The following are equivalent:

1. \(F_n\) is prime.
2. Every \(p\mid F_n\) has \(v_2(p-1)\ge E\). In the upward trace chart this means all selected primes split fully through the first \(E-(n+1)\) binary steps.
3. There exists an integer \(z\) with
\[
z^{\,2^{E-(n+1)}}\equiv 2\pmod {F_n}.
\]

This is a certificate of an individual primality, not a way to show uniformly that the certificate fails at later levels. It is an elementary special-shape refinement of the [Brillhart–Lehmer–Selfridge \(N-1\) carry viewpoint](https://doi.org/10.1090/S0025-5718-1975-0384673-1), not a claim of a stronger general-purpose test.

## The fixed Fermat shape forbids any two-factor carry

Set \(D=2^E\) and assume every prime divisor of \(N\) is \(1\bmod D\). If \(N\) were composite, group its factors into
\[
N=(1+Da)(1+Db),\qquad 1\le a\le b.
\]
If \(2E>M\), the product exceeds \(N\) already by size. Otherwise set \(Q=2^{M-2E}\). Multiplying and comparing with \(N\) gives
\[
a+b=Dc,\qquad ab=Q-c,\qquad c\ge1.
\]
When \(3E>M\), we have \(Q<D\), whereas \(a+b\le ab+1\le Q\), an immediate contradiction. This is the familiar cube-root-scale argument.

In the remaining case set \(j=M-3E\ge0\), so \(Q=D2^j\). Since \(b\ge(a+b)/2\), the smaller factor coefficient obeys
\[
a\le \frac{2ab}{a+b}<\frac{2^{j+1}}{c},
\qquad 1\le c\le 2^j.
\]
Now multiply the relation \(b=Dc-a\) by \(a\) and eliminate \(ab\):
\[
D(ac-2^j)=a^2-c.
\]
This is the second carry constraint. The hypothesis \(7E\ge2M+2\) is exactly \(E\ge2j+2\), so \(a^2<D\) and \(c<D\). The right hand side is strictly between \(-D\) and \(D\), whence both sides vanish. We get \(c=a^2\) and \(a^3=2^j\), impossible because \(j\equiv M=2^n\not\equiv0\pmod3\). The argument includes repeated prime factors.

## The witness is precisely the splitting address

For any \(p\mid F_n\), \(2\) has exact multiplicative order \(2^{n+1}\) modulo \(p\). In the cyclic group \(\mathbb F_p^\times\), \(2\) is a \(2^{E-(n+1)}\)-th power exactly when \(v_2(p-1)\ge E\). If condition 2 holds, choose such roots modulo all the primes. The derivative of \(X^{2^{E-(n+1)}}-2\) is nonzero at each root because the primes are odd and the root is a unit; Hensel lifting and CRT give the single root modulo \(N\) in condition 3. The implication back is immediate by reduction. Since a prime \(N\) itself has \(v_2(N-1)=M\ge E\), this proves the equivalence.

For \(F_5\) the certificate asks for \(E=10\), i.e. four split steps above conductor exponent 6; its two marked factors both stop after one. In general the budget is about \(2M/7\), rather than \(M/3\) for a single carry and \(M/2\) for a simple lower bound on the smallest prime factor. The saving uses the fact that the remaining cofactor in \(N-1\) is itself a pure power of two. It does not follow merely from bounded height of the mark.


## A third carry improves the sufficient scale to three-elevenths

The same equivalence actually holds with
\[
E=\max\bigl(n+1,\lceil(3M+5)/11\rceil\bigr).
\]
Only sufficiency of universal splitting needs attention. If \(3E>M\) use the first carry, and if \(E\ge2j+2\) with \(j=M-3E\), use the original second carry. The intervening value \(E=2j+1\) would give \(M=7j+3\), impossible for a power of two modulo 7. Thus assume \(E\le2j\). Write \(B=2^j\), and define the next small integer
\[
b_0=ac-B=(a^2-c)/D.
\]
We have \(c\le B<D\) under \(2E\ge3j+5\), so \(b_0\ge0\). Equality would again give \(a^3=B\), impossible. Consequently
\[
1\le b_0<4B^2/(Dc^2),\qquad c^2<4B^2/D.
\]
Substituting \(ac=B+b_0\) back into the second carry yields the **third carry**
\[
D\bigl(b_0c^2-2^{2j-E}\bigr)=2Bb_0+b_0^2-c^3.
\]
The right side is positive: \(c^3<2^{3+3j-3E/2}<2B\). It is also strictly less than \(D\): the ratios of the first two terms to \(D\) are bounded, respectively, by \(2^{3+3j-2E}\le 1/4\) and \(2^{4+4j-3E}\le 2^{-(j+7)/2}\). This contradiction proves the improvement, since \(11E\ge3M+5\) is exactly \(2E\ge3j+5\). The \(F_5\) example still requires the same four split steps; for large \(n\) the leading length coefficient changes from \(2/7\) to \(3/11\).
