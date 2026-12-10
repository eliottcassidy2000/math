# Either one-sided primorial divisor bound is equivalent to GRH for Dirichlet beta

December 10, 2026. Extends [the primorial divisor prime-race law](square_divisor_primorial_tail_prime_race_law_20261210.md) and [the uniform progression divisor estimate](square_divisor_nested_wheel_sign_oscillation_progressions_20261210.md). No linear independence of zero ordinates is needed for this equivalence, and no bound is asserted unconditionally.

For integer \(Y\ge3\) let \(Q_Y=\prod_{p\le Y}p\). In the *finite* sample of positive square roots \(m\le Q_Y^2\) in the class \(1\bmod Q_Y\), let \(T_Y\) be the total proper-divisor weight of \(m^2\), and \(N_Y\) the weight of divisors \(3\bmod4\); as before a divisor is weighted by its size. Write \(V_Y=N_Y/T_Y-1/2\) for large \(Y\). Then each of the following, separately, is equivalent to the Riemann hypothesis for \(L(s,\chi_4)\) (the Dirichlet beta function):
\[
\begin{array}{ll}
\text{upper:}& \forall\epsilon>0,\quad V_Y\le Y^{-1/2+\epsilon}
                         \quad\text{for all sufficiently large integers }Y,\\
\text{lower:}& \forall\epsilon>0,\quad V_Y\ge- Y^{-1/2+\epsilon}
                         \quad\text{for all sufficiently large integers }Y.
\end{array}
\]
The two-sided version follows. The constants are absorbed by slightly decreasing \(\epsilon\). One can restrict to positive rational \(\epsilon<1/2\); each finite comparison is then an exact integer comparison, after clearing the denominator \(2T_Y\) and raising the two nonnegative sides to the denominator power of the exponent. This is for the single conductor-four \(L\)-function, not all of GRH.

In particular any off-line zero \(\rho\) with \(\beta=\Re\rho>1/2\) forces both signs of \(V_Y\) infinitely often, with excursions exceeding \(Y^{\beta-1-\eta}\) in magnitude for every \(\eta>0\). Notably an *eventual* sign on consecutive wheels would already force beta GRH, even though it is not expected from the conditional race distribution.

## The filter carries the off-line singularities

Put
\[
F(x)=\log S_{Q_{\lfloor x\rfloor}}
 =\sum_{p>x}a_p,\qquad
a_p=\log\frac{1+\chi_4(p)/p^2}{1-p^{-3}}\quad(p>2).
\]
The log summand is \(\chi_4(p)/p^2+O(p^{-3})\). Initially for \(\Re s<1\), the Mellin integral of \(F\) equals
\[
M(s)=\int_1^\infty F(x)x^{s-1}dx
=\frac{\mathcal A(s)-\mathcal A(0)}s,\qquad
\mathcal A(s)=\sum_{p>2}a_pp^s .
\]
This comes from integrating each prime's step on \(1\le x<p\). The error \(O(p^{-3})\) is holomorphic for \(\Re s<2\). Removing the terms of degree at least two in the Euler expansion of \(\log L(2-s,\chi_4)\) is holomorphic for \(\Re s<3/2\), by absolute convergence. Thus \(\mathcal A(s)\) continues locally as \(\log L(2-s,\chi_4)\) plus a holomorphic term in that region. It has an unavoidable logarithmic singularity at \(s=2-\rho\) for any zero with \(\Re\rho>1/2\) (differentiate to see its pole). Along the real interval \(s<3/2\) the continuation is regular because beta is strictly positive at every positive real argument, by its alternating series. The apparent denominator at \(s=0\) is removable.

Suppose \(F(x)\) satisfies either one-sided bound at scale \(x^{-c}\), where \(c>\Re(2-\rho)\) and \(c<3/2\). For suitable sign and constant, \(g(x)=\pm F(x)+C x^{-c}\) is eventually nonnegative. Its Mellin transform still has the nonreal singularity at \(2-\rho\), since the added term has its only pole at the real point \(c\). It is regular near every real \(s<c\). This contradicts the positive Mellin abscissa theorem: an eventually nonnegative function's finite upper convergence abscissa must be a real singular point. For completeness, truncate the finite initial interval; Taylor coefficients of the remaining integral about any real interior point are nonnegative, because \(\log x\ge0\). If the continuation were regular at the abscissa, choose an interior real center close enough to it so a Taylor disk crosses it inside the domain of continuation. Tonelli applied to the positive Taylor series would extend convergence past the abscissa. This proves the needed theorem directly. A nonreal singularity left of \(c\) forces the abscissa no further right than that singularity, giving the contradiction above.

Under beta GRH the standard fixed-character explicit formula gives \(\sum_{p\le x}\chi_4(p)\log p=O(\sqrt{x}\log^2(2x))\) (remove prime powers from the von Mangoldt version, e.g. [the truncated explicit-formula setup in Kandhil et al.](https://link.springer.com/article/10.1007/s00208-026-03383-y)). Partial summation yields \(F(x)=O(x^{-3/2}\log^2(2x))\). Conversely either one-sided estimate at all \(c=3/2-\epsilon\) rules out every zero to the right of \(1/2\) by the preceding contradiction; the beta functional equation reflects the other half.

## Passing to the finite integer readout

The Euler coefficient \(K_{Q_Y}-1\sim1/(Y\log Y)\) by the prime number theorem and partial summation; the \(p^{-3}\) terms and higher products are smaller. Also \(F(Y)\to0\), so \(S_{Q_Y}-1=F(Y)(1+o(1))\) with the same sign. Exactly,
\[
\nu_{Q_Y}-\tfrac12=\frac{1-S_{Q_Y}}{2(K_{Q_Y}-1)}.
\]
The uniform progression estimate at \(X=Q_Y^2\) shows that the observed \(V_Y\) differs from this expression by \(O(\log(Q_Y^2)/(Q_Y(K_{Q_Y}-1)))\), exponentially small in \(Y\) since \(\log Q_Y\sim Y\). The upper and lower bounds therefore translate into the opposite one-sided bounds for \(F\) at exponent \(-3/2+\epsilon\), with harmless logarithms and constants absorbed by changing \(\epsilon\). Since \(F\) is constant between integer cutoffs, testing integers loses no Mellin information. The same argument with \(c=2-\beta+\eta'\), with \(0<\eta'<\min(\eta,\beta-1/2)\), gives both quantified excursions.
