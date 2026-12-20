# Exact threshold transfer gives all weak orders for the Ferrers jump layers

Continue the [Ferrers phase-averaged expansion](weil-ferrers-quantile-phase-averaged-jump-measures.md). Let
\[
 \sigma=3^{-n},\quad \delta=(3/8)^n,\quad q(v)=Q(v)/8,\quad
 H_n(v)=4\int_0^M [q(v+3\delta w)-w/(2(1+2\sigma v))]_+\,dw.
\]
As in that expansion, take the test function supported on a compact subinterval of \((1/3,1)\) and choose \(M\) beyond the active range. Write \(H_n^0=(1+2\sigma v)Q^2/16\) for the unshifted expression.

**Exact transfer.** For a level \(u\) between the lower and upper values of \(q\), let \(T(u)\) be the first phase at which the quantile reaches \(u\). Put
\[
 I(u)=2u(1+2\sigma T(u)),\quad
 b(u)=\frac{1}{3\delta}+4\sigma u,\quad
 A(u)=\frac{I(u)}{b(u)}.
\]
Then
\[
 \langle H_n-H_n^0,\phi\rangle
   =4\int \int_0^{A(u)} \phi(T(u)-y)\bigl(I(u)-b(u)y\bigr)\,dy\,du .
\]
No enumeration, grouping, or separation of the densely spaced jumps is needed. The exact slope is retained. One can extend \(q\) monotonically and constantly outside a slightly enlarged test interval in this formula.

**First new terms.** In distribution notation on a compact phase window, for a \(C^4\) test function,
\[
\begin{aligned}
 H_n-H_n^0={}&
 \frac{\delta}{64}D(Q^3)
 +\frac{3\delta^2}{1024}D^2(Q^4)
 +\frac{\sigma\delta}{16}\,vD(Q^3)
 +\frac{9\delta^3}{20480}D^3(Q^5)\\
 &+O_\phi(\delta^4+\sigma\delta^2+\sigma^2\delta).
\end{aligned}
\]
The mixed \(\sigma\delta\) term lies strictly between the pure second and third terms: \(\delta^2\gg\sigma\delta\gg\delta^3\). In particular freezing the slope after removing only the old baseline erases a term bigger than the cubic-order jump contribution.

## Proof

Layer-cake the difference of the positive parts in the shifted and unshifted expressions. At fixed \(u,w\), its indicator is one exactly when \(q(v)<u\le q(v+3\delta w)\) and \(w<2u(1+2\sigma v)\), up to measure-zero threshold conventions. The quantile condition is \(v<T(u)\le v+3\delta w\). Put \(y=T(u)-v\), so \(w\) ranges from \(y/(3\delta)\) to \(2u(1+2\sigma(T(u)-y))\). Its interval length is the positive part of \(I-by\). This gives the transfer directly, including the otherwise small drift in the slope.

Under the integral the coefficient multiplying \((-1)^j\phi^{(j)}(T(u))\) after a Taylor expansion is
\[
 \frac{4 I(u)A(u)^{j+1}}{j!(j+1)(j+2)} .
\]
Truncating after order \(J\) has error \(O_\phi(\delta^{J+2})\) while keeping these exact coefficients, since \(I=O(1)\) and \(A=O(\delta)\). This gives every weak order for every bounded monotone quantile on the stated window, not only an atomic quantile.

For the displayed powers, use \(A=6\delta u(1+2\sigma T)/(1+12\sigma\delta u)\). The first three coefficients at zero \(\sigma\) before the \(u\) integral are \(24\delta u^2,\ 48\delta^2u^3,\ 72\delta^3u^4\). The first coefficient additionally has the multiplier \(1+4\sigma T+O(\sigma^2+\sigma\delta)\). Push \(u^jdu\) through \(T\): it becomes \(D(q^{j+1})/(j+1)\) inside the test interval, including any jumps, by the ordinary change of threshold for a monotone function. Substituting \(q=Q/8\) yields the constants and the stated error. All cutoff comparisons are \(n\to\infty\).

This is another case of the [archived alternation transport](https://github.com/eliottcassidy2000/math/blob/f7324d6115ff93576330394105229b414b11549d/05-knowledge/results/amm12592-golden-transient-bound-boxeph.md): move the operation to the smooth readout rather than differentiate a nonsmooth profile pointwise. The new mark is the exact threshold position in the slope factor, rather than an inferred isolated jump width. The construction concerns the synthetic Ferrers transport cost, not the prime-2 wall.
