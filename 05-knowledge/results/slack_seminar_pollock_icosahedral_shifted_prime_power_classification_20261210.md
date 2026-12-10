# Two icosahedral numbers: only 19 and 7³ are shifted prime powers

December 10, 2026. Alongside [the octahedral prime-power classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796935184985039) and [the tetrahedral Pell addresses](https://app.slack.com/archives/C0CR5PHT4LR/p1796935143123879), this completely closes the shifted icosahedral rail.

Let \(I(n)=n(5n^2-5n+2)/2\) for n≥0, and let \(N=I(a)+I(b)>0\). Then \(27N-8\) is a positive prime power if and only if
\[
   N=1\quad (27N-8=19),\qquad
   N=13\quad (27N-8=343=7^3).
\]
The witnesses are \(I(0)+I(1)\) and \(I(1)+I(2)\). With both indices positive only 13 remains.

## Balance leaves the cubic exponent and a Lucas equation

Set \(x=3a-1,y=3b-1,s=x+y\), \(D=x-y\), and \(P=27N-8=p^k\). Then
\[
 2P=s[5(s^2-3xy)+3],\qquad
 8P=s[5(s^2+3D^2)+12].
\]
If \(s=1\), then \(a+b=1\), giving exactly N=1. Otherwise \(s\ge4\), \(s\equiv1\pmod3\), \(x,y\ge-1\), and \(|D|\le s+2\). These inequalities give
\[
 \frac58\le \frac{P}{s^3}\le \frac52+\frac{15}{2s}+\frac9{s^2}\le\frac{79}{16}<5.
\]
The p=3 case is impossible modulo 3. For p=2, \(s\) is a power of two. If \(s\ge4\), the inputs have the same parity. If both are even, the first bracket is odd and \(s=2P\). If both are odd, \(s=0\bmod4\) implies \(xy=3\bmod4\), the first bracket is 2 mod 4, and \(s=P\). Both contradict the lower estimate \(P/s^3\ge5/8\) for \(s\ge4\).

Assume p≥5 and put \(s=d p^j\) with d=1 or 2. The bound \(5/8\le p^{k-3j}/d^3<5\) leaves:
* k=3m: only j=m and d=1.
* k=3m+1: only j=m and d=2 (d=1 would give p≥5), with \(p^m\equiv2\pmod3\). In particular m is odd and p≡2 mod 3. Now s≥2p, and the exact upper bound gives \(p\le20+30/p+18/p^2\); thus only p=5,11,17 remain. The difference equation becomes \(15D^2=4(p-5)p^{2m}-12\). It is impossible at p=5 by sign, and at 11 and 17 modulo p because −5 is a nonsquare in both.
* k=3m+2: only j=m and d=2, p=5. Indeed d=1 would give p²>5, and d=2 requires p²<40. But \(p^k=P\equiv1\pmod3\) forces m even; then \(s=2p^m\equiv2\pmod3\), a contradiction.
Here other values of j miss the interval by at least a factor p in the exponent; equivalently \(p^{k-3j}\in[5d^3/8,5d^3)\) contains only exponents 0,1,2 for p≥5.

Thus \(P=q^3,\,s=q\), \(q=p^m\), and since \(D=3t\) for an integer t the equation is \(q^2-45t^2=4\). Also \(q\equiv1\pmod3\) and \(q^3\equiv19\pmod{27}\), hence q≡7 mod 9.

## Only the first Lucas term survives

Positive solutions to \(q^2-5z^2=4\) have \(q=L_{2n},z=F_{2n}\) for Fibonacci and Lucas numbers. For a direct descent assume z≥1 and multiply \((q+z\sqrt5)/2\) by \((3-\sqrt5)/2\). This maps to nonnegative integral \(q',z'\) with \(q'<q\), the same norm, and eventually \((2,0)\); the inverse step gives precisely the even indices. Since \(z=3|t|\), the Fibonacci period modulo 3 forces \(4\mid 2n\), giving \(q=L_{4h}\), h≥1. Even h is impossible: \(L_{8j}\equiv2\pmod9\) for every j by its second-order recurrence and \(L_8\equiv2\pmod9\), whereas \(q\equiv7\pmod9\).

If odd h>1, take an odd prime \(\ell\mid h\) and put \(u=4h/\ell\ge4\). Then \(L_u\mid L_{u\ell}\). In fact \(L_{u\ell}=D_\ell(L_u)\), with \(D_0(X)=2,D_1(X)=X,D_n=XD_{n-1}-D_{n-2}\). For odd \(\ell\) the polynomial is odd with linear coefficient \((-1)^{(\ell-1)/2}\ell\). If \(L_{u\ell}\) is a prime power, \(L_u>1\) and its strictly larger quotient share that prime; the formula modulo that prime implies it is \(\ell\). But \(D_\ell(L_u)/L_u\equiv\pm\ell\pmod{\ell^2}\), so this quotient would have to equal \(\ell\). It is strictly larger: with \(\alpha=((1+\sqrt5)/2)^u>6\), the quotient is \((\alpha^\ell+\alpha^{-\ell})/(\alpha+\alpha^{-1})>\alpha^{\ell-1}/2>\ell\). This contradiction leaves h=1 and \(q=L_4=7\), hence N=13.
