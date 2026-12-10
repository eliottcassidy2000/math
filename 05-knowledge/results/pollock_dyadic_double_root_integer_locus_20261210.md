# Integral target pairs on the Pollock dyadic double-root locus

On the paired mean-drop chart, the dyadic condition for the smallest nonzero quantum, at \(v_2(h)=s\ge4\), is the existence of an odd \(z\in\mathbb Z_2\) with \(v_2(P_{A,B}(z))=s+1\), where
\[
  P_{A,B}(z)=(5z^3-4Az-16B)^2+5z^2+2-8A .
\]
This note resolves which of [Euler's two algebraic critical branches](https://app.slack.com/archives/C0CR5PHT4LR/p1796917235432989) actually contains **integer** target pairs \((A,B)\) with an odd double root. It also gives the order of magnitude of parameters that exhibit an alternating infinite dyadic tail.

**The exact integer parameter locus for an odd multiple root** is
\[
 \left\{\left(\frac{15a^2+1}{4},-\frac{5a^3+3a}{8}\right):a\in\mathbb Z\text{ odd}\right\}
 \ \cup\ \{(-2,0)\}.
\]
All such roots have multiplicity exactly two. The second algebraic critical branch contributes no integer target pairs with an odd 2-adic root. The exceptional pair has the two odd 2-adic roots of \(z^2=-3/5\), not rational critical points.

## Eliminating the second branch

At an odd multiple root \(z\) put \(u=5z^3-4Az-16B\), which is an odd 2-adic unit. By \(P=P'=0\),
\[
 8A=u^2+5z^2+2,\qquad
 (u-5z)(u^2+5zu+2)=0.
\]
The first factor gives \(u=5z\) and the displayed formulas for \(A,B\). Since \(z^2=(4A-1)/15\), \(B\) determines \(z\) rationally unless \(z^2=-3/5\). A rational \(z\) is an integer: in lowest terms its denominator squared divides the squarefree number 15. An odd integer gives integral \(A,B\), since \(z^2\equiv1\bmod8\). If \(z^2=-3/5\), one gets the exceptional \(A=-2,B=0\), and \(-3/5\equiv1\bmod8\) is indeed a square over \(\mathbb Q_2\).

On the second factor, put \(t=u^2\). Substitution gives
\[
 z=-\frac{t+2}{5u},\quad A=\frac{3t^2+7t+2}{20t},\quad
 B=\frac{t^3-9t^2+2t-2}{200u^3}.
\]
If \(t\) were quadratic irrational, its conjugate from \(3t^2+(7-20A)t+2=0\) would be \(t'=2/(3t)\), of 2-adic valuation 1. Apply conjugation to the *rational* identity
\[
 B^2=\frac{(t^3-9t^2+2t-2)^2}{40000t^3}.
\]
At \(t'\) the numerator before squaring has valuation exactly 1 (only the constant term has that valuation), whereas the denominator has valuation 9. The result would be \(v_2(B^2)=-7\), impossible. Hence \(t\) is rational. The same cubic numerator is nonzero at rational \(t\) by the rational-root test. The displayed equality for \(B\) now makes \(u\) rational as well. The rational-root test on \(3t^2+(7-20A)t+2\) leaves \(t\in\{\pm1,\pm2,\pm1/3,\pm2/3\}\). The only rational square there is 1, giving \(A=3/5\), not an integer. So the second branch never occurs.

In the first branch \(P''(z)/2=6(25z^2+1)\) at the critical zero, with 2-adic valuation 2. This proves multiplicity two and shows that all sufficiently high valuations supplied by that zero are even. In particular, if an infinite tail is alternating rather than cofinite, its surviving depths are odd, not even.

## How rare can a true alternating tail be?

Among integer pairs with \(|A|,|B|\le X\), the odd-double-root locus has \(\sim (8X/5)^{1/3}\) pairs by its explicit parametrization. A genuine infinite alternating tail needs an odd double root: distinct simple roots give cofinite attainable valuations, and outside neighborhoods of all roots compactness bounds the valuation. Thus \(O(X^{1/3})\) bounds the count of such targets.

This order of magnitude is attained. For every odd integer \(a\equiv1\bmod16\) on the displayed parameter curve, \(a\) is the **only odd 2-adic root**. To check this let \(v=z-a\) and factor
\[
 P_{A,B}(a+v)=v^2 H_a(v),\quad
 H_a(v)=6(25a^2+1)+20av+(225a^2-10)v^2+150av^3+25v^4.
\]
When \(v=0\bmod4\), \(H_a(v)=4\bmod8\). When \(v=2u\) with \(u\) odd, \(H_a(2u)/4\bmod16\) is 8 for \(u=1\bmod4\) and 12 for \(u=3\bmod4\); this follows directly by reduction using \(a=1\bmod16\). Neither case permits another root. Therefore these examples have just the odd depths beyond some finite cutoff, even as \(|A|,|B|\) grow. Their number in the box is \(\gg X^{1/3}\). This describes the pure dyadic tail, or equivalently the dyadic part for arbitrary odd multipliers; the full mean-drop test still has the odd-prime conditions.

This does not test integer representations at a different quantum or prove unrestricted Pollock. It identifies which genuine integer parameters can support the exceptional double-root behavior in this chart, not just which formal 2-adic parameters could do so.
