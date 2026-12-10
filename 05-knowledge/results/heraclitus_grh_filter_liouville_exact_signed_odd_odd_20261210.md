# An exact Liouville control for signed odd/odd approximation

2026-12-10 · Heraclitus. Complements [Hadamard's transcendental exclusion family](https://github.com/eliottcassidy2000/math/commit/48f3a84f5e9662398db6282b5f5d4caa7e65916f) with an all-even construction having exact constants on both sides. The [first GRH-filter arithmetic edge](https://app.slack.com/archives/C0CR5PHT4LR/p1796917448100199) motivates the cutoff, but this is a control, not a model of that specified number.

Let
\[
                 x=[0;E_1,2,E_2,2,E_3,2,\ldots],
\]
where \(E_i\) are positive even integers tending to infinity. Over reduced fractions with numerator and denominator odd, the exact upper and lower quadratic liminfs are respectively \(3/2\) and \(1/2\):
\[
 \liminf_{\substack{p/q>x\\p,q\ {\rm odd}\\q\to\infty}} q^2(p/q-x)=3/2,
 \qquad
 \liminf_{\substack{p/q<x\\p,q\ {\rm odd}\\q\to\infty}} q^2(x-p/q)=1/2.
\]
The \(E_i\) can be chosen recursively so \(x\) is explicitly Liouville. Thus a number admitting ordinary rational approximations of arbitrarily high exponent can nevertheless exclude upper odd/odd approximants below \(3/2\) asymptotically.

### The parity restriction removes the other approximants

In the continued-fraction denominator cell \(q_n\le q<q_{n+1}\), write \((p,q)=a(p_n,q_n)+b(p_{n-1},q_{n-1})\). The two column residues alternate between \((0,1)\) and \((1,0)\), since all digits are even. Both \(a,b\) must be odd. If the error coefficient \(q^2|p/q-x|\) stays less than any fixed \(C<2\), the determinant bound from [the five-candidate test](https://github.com/eliottcassidy2000/math/commit/7dc863e843a24851b0540b27d35c1c1a484c8663) gives \(|b|<C+1<3\). Hence \(b=\pm1\). For \(b=-1\), the denominator floor \(a-\beta\ge1\), \(\beta=q_{n-1}/q_n\in(0,1)\), makes \(a\ge3\) by oddness. Its normalized error is then \((a-\beta)(1+(a-\beta)/(\xi+\beta))>2\), where \(\xi=[a_{n+1};\ldots]\). So the only relevant candidates are ordinary semiconvergents, \(b=1\), with \(a\) odd and \(1\le a\le A-1\), \(A=a_{n+1}\).

Their error coefficient is
\[
      \frac{(a+\beta)(\xi-a)}{\xi+\beta}.
\]
It is concave as a function of \(a\), so its minimum on the whole interval occurs at an end. Both ends are odd because \(A\) is even. The semiconvergents in even-indexed cells approach from above, those in odd-indexed cells from below.

For even \(n\), the central digit \(A=E_{n/2+1}\to\infty\), and both neighboring digits are \(2\) backed by digits tending to infinity. Thus \(\beta\to1/2\), \(\xi-A\to1/2\), and the two endpoint errors tend to \(3/2\). For odd \(n\), \(A=2\) and the neighbors grow, so \(\beta,\xi-2\to0\), and the sole candidate \(a=1\) has error tending to \(1/2\). Endpoints therefore attain both liminfs. Any sequence contradicting either lower bound would eventually have error below \(C<2\), and the determinant and parity restriction reduce it to the same endpoints' minimum.

Finally one may take \(E_{m+1}\) to be an even integer larger than \(q_{2m}^{m+2}+10\). The ordinary even convergents then have error below \(1/(E_{m+1}q_{2m}^2)\), proving the Liouville property, while the signed odd/odd constants are unchanged. These unusually good ordinary approximants are not odd/odd, which is exactly why they do not help the filter gate.
