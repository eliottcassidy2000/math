# Pollock mean drops: a closed test for the smallest nonzero quantum

This sharpens [Euler's residue certificate for each quantum](https://app.slack.com/archives/C0CR5PHT4LR/p1796916966350449) and [the mean-drop-eight example](https://app.slack.com/archives/C0CR5PHT4LR/p1796916917385339). The quarter-integer branch has a simple closed rule at its first three dyadic depths. In particular **\(h=8\) admits the smallest nonzero quantum for every target pair \((A,B)\)**, not just \((16,9)\).

Let the target be \(5F(M)+AM+B\), \(F(x)=(x^3-x)/6\), and require five integral offsets with sum \(-h\), \(h>0\). In the near-boundary paired normal form write \(z=4k\), use opposite-sign pairs \(s/2\pm u,t/2\pm v\), and put \(d=s+2k,\ e=u-v,\ S=u+v\). The fifth offset is \(z-h\). The exact equations are
\[
s=d-2k,\quad t=-d-2k,\qquad
deS=P_h(k):=2B+(h^3-h)/3-(5h^2-2A)k+25hk^2-40k^3,
\]
\[
Q_2=S^2+e^2+d^2+20k^2-8hk+h^2,\qquad
M=(Q_2-2A-hk)/h .
\]
These follow by expanding the two moment equations as in the adjacent-mean normal form. The least potential positive value of \(|de|\) is \(1/4\): \(d,e\) are both integral when \(z\) is even and both strict half-integers when \(z\) is odd.

**Closed criterion for \(|de|=1/4\).** It is impossible unless \(8\mid h\). Write \(h=2^\nu h_0\) with \(h_0\) odd and \(\nu=3,4,5\). A branch at this quantum exists exactly when the sextic
\[
  \bigl(-5z^3+4Az+16B+8(h^3-h)/3\bigr)^2+5z^2+2-8A
       \equiv0\pmod{h_0}
\]
has a solution, and the following additional dyadic test holds:
\[
\begin{array}{c|l}
\nu&\text{dyadic test}\\ \hline
3&\text{none};\\
4&B\equiv A(A+1)/2\pmod2;\\
5&B\equiv A(A+1)/2+1\pmod2.
\end{array}
\]
Every allowed class yields infinitely many rescues at this quantum. For \(\nu\ge6\) the same sextic remains the exact odd-part test, but this note does not simplify the higher dyadic test.

## Why divisibility by eight is forced

Swap the two pairs if needed to take \(d=1/2\), so \(z\) is odd. Integrality of \(hk\) forces \(4\mid h\). Put
\[
 T=8P_h(z/4)=-5z^3+(25h/2)z^2-2(5h^2-2A)z+16B+8(h^3-h)/3 .
\]
Then \(S=|T|/2\), \(e=\operatorname{sgn}(T)/2\). The first paired offsets are integers precisely when \(1-z+|T|+\operatorname{sgn}(T)\equiv0\bmod4\), which simplifies to \(T\equiv z-2\bmod4\), since \(T+1\) is even. The second pair gives the same test. But \(T\equiv-z+h/2\bmod4\), so this is equivalent to \(8\mid h\). In that case every odd \(z\) meets the offset-integrality test.

## The remaining modulus

It remains to impose integral \(M\), equivalently
\[
 U=T^2+5z^2+2-9hz+4h^2-8A\equiv0\pmod{4h}.
\]
To reduce modulo \(h_0\), retain the constant \(8(h^3-h)/3\). It vanishes there when \(3\nmid h_0\), but can survive at the last 3-adic digit otherwise. The other terms in \(h\) vanish, leaving:
\[
 \bigl(-5z^3+4Az+16B+8(h^3-h)/3\bigr)^2
                  +5z^2+2-8A\equiv0\pmod{h_0}.           \tag{*}
\]
This is the odd-part test in the theorem.

For the dyadic computation at \(\nu=3,4,5\), set \(v=(z^2-1)/8\). Modulo \(2^{\nu+2}\) use
\[
T\equiv z(4A-5z^2)+(h/2)z^2+16B.
\]
The square-plus-offset part not using \(h,B\) satisfies
\[
 z^2(4A-5z^2)^2+5z^2+2-8A
       \equiv16(A-1)(A-2)+64v^2\pmod{128}.
\]
This follows by expanding \(z^2=1+8v\); the linear coefficient is a multiple of 128. The cross term involving \(h\) together with \(-9hz\) gives \(2h\bmod4h\), and its square is \(h^2/4\); the \(B\) cross term reduces to \(-32Bz\bmod128\). At \(\nu=3\) the \(h\)-terms cancel and the rest vanish modulo 32 for every odd \(z\). At \(\nu=4\) the condition modulo 64 becomes \((A-1)(A-2)/2+B+1=0\bmod2\), which is the stated parity. At \(\nu=5\), it becomes
\[
 (A-1)(A-2)/2 + 2v^2 - Bz +2=0\bmod4.
\]
Its parity requires the stated opposite congruence; it also suffices, because replacing \(z\) by \(z+4\) preserves \(z\bmod4\) and flips \(v\bmod2\), allowing either remaining even residue. CRT with (*) now gives the full progression.

Choose \(|z|\to\infty\) along any passing progression. The paired offsets and \(M\) are integral and satisfy the exact moment equations. Because \(S=|T|/2\), the corresponding leading normalized excess is \((\sqrt h/160)^{1/3}\), the smallest possible nonzero branch. A zero-quantum branch, if available for a target, is a separate smaller possibility. For example \(h=8\) has no odd test and no dyadic test, whereas at \(h=16\), \((A,B)=(16,9)\) fails the dyadic test even though the raw quarter-integer offsets are legal.
