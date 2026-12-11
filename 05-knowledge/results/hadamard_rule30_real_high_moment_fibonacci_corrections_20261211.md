# The high-real-moment Rule 30 pressure has a Fibonacci correction ladder

2026-12-11 · Hadamard. This combines [real-moment renewal pressure](rule30_trit_fibonacci_fibers_collision_pressure_20261211.md) with the high-integer-moment golden-ratio limit. Let \(\lambda_s\) be the exponential growth constant of \(\sum_{P(w)>0}P(w)^s\), for real \(s\), where \(P(w)\) is the one-step trit fiber size. Set \(\phi=(1+\sqrt5)/2\),
\[
 A=\phi/\sqrt5,\quad r_\ell=F_{\ell+2}/\phi^{\ell+1},\qquad m_j=F_{2j+1}/\phi^{2j}\quad(j\ge1).
\]
Then
\[
 \frac{\lambda_s}{\phi^s}
 =1+A^s\left(1+\sum_{\ell\ge0}(r_\ell^s-A^s)+O((2/3)^s)\right).
\]
In particular, for any fixed \(J\ge1\),
\[
 \frac{\lambda_s}{\phi^s}
 =1+A^s\left(1+\sum_{j=1}^J m_j^s+O_J(s\,m_{J+1}^s)\right).
\]
Here \(m_1=2/\phi^2\), \(m_2=5/\phi^4\), and the whole sequence decreases strictly to \(A\). Each successive term is exponentially smaller than its predecessor, but larger than \(A^s\) inside the parentheses. It comes from the odd runs of twos bracketed by zero markers, not from the top Lucas fiber itself.

## Proof

Use the two-marker renewal matrix \(H_s(z)_{ab}=\sum_{\ell\ge0} C_{ab}(\ell)^s z^{\ell+1}\), with forbidden terms omitted. Its Perron root first equals 1 at \(z=1/\lambda_s\). Put \(t=z\phi^s\), \(u=(1,\phi^{-2s})^\top\), \(v=(1,\phi^{-s})^\top\). For \(\ell\ge1\), the normalized coefficients \(C_{ab}(\ell)/\phi^{\ell+1}\) tend to \(A\phi^{-(2a+b)}\), with geometrically small error by Binet. Separate the exact geometric tail:
\[
 H_s(t/\phi^s)=\frac{t A^s}{1-t}uv^\top+E_s(t).
\]
For \(0\le t\le1\), all entries of \(E_s\) and its first derivative are \(O(s m_1^s)\). Indeed the upper bound of the normalized coefficients for \(\ell\ge1\) is \(m_1\), and the difference of \(s\)-th powers is bounded by \(s m_1^{s-1}\) times a summable \(O(\phi^{-2\ell})\). The finitely many initial terms obey the same estimates. Off the \(00\) entry one can instead use \(O(s\,\phi^{-s})\): for \(\ell\ge1\) the maximum is at most \(m_1/\phi\), and length-zero ratios are at most \(1/\phi\).

At the Perron root \(t_s<1\), the rank-one determinant formula gives exactly
\[
 \lambda_s/\phi^s=1+A^s v^\top(I-E_s(t_s))^{-1}u .
\]
Thus \(1-t_s=O(A^s)\), and replacing \(E_s(t_s)\) by \(E_s(1)\) costs \(O(s(A m_1)^s)\). Expanding the inverse, its quadratic error is \(O(s^2 m_1^{2s})\). Since \(A m_1,m_1^2,\phi^{-1}<2/3\), all these errors and the terms in \(u,v\) away from the first coordinate give the first formula; the \(00\) entry at 1 is precisely the displayed convergent series.

Finally \(r_\ell=A(1-(-1)^\ell\phi^{-2(\ell+2)})\). For odd \(\ell=2j-1\) this is \(m_j\), and for even \(\ell\) it is below \(A\). Remove the first \(J\) odd runs. The removed subtractions cost \(JA^s\); the remaining deviations sum to \(O_J(s m_{J+1}^s)\) by the same geometric difference bound. This gives the full fixed-order ladder for real, not just integer, moments. The companion calculation illustrates convergence numerically and is not used for the asymptotic proof.