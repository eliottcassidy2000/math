# Hard and average zero budgets release on different Fibonacci windows

Euler's average-budget capacity uses the canonical Gibbs cells.
The identical golden cutoff for hard budgets does **not** mean
the two budgets have the same finite-depth loss.

Put \(n=w-1\), let \(Z_w(t)\) be the canonical-cell partition
function with one factor \(t\) per preterminal zero, and let
\(M=Z_w(1)=F_{w+1}\). For \(r^2=r+t\) with \(r>0\), \(s=1-r\),
the exact formula (\(w\ge3\)) is
\[
 Z_w(t)=
   \frac{(r+1)r^{\,w-1}-(s+1)s^{\,w-1}}{2r-1}.
\]
Indeed exclude or include the terminal uncharged zero,
leaving a path on \(w-2\) or \(w-3\) charged sites respectively.
The path recurrence is \(P_j=P_{j-1}+t P_{j-2}\), \(P_0=1\),
\(P_1=1+t\), which gives the formula.

Under uniform canonical cells the mean number of charged zeros
and the variance per \(n\) are
\[
 \mu_w=n\frac{5-\sqrt5}{10}
       -\frac{3}{5(\varphi+1)}+O(n\eta^n),
 \qquad
 \varsigma^2=\lim_{w\to\infty}\frac{\operatorname{Var}z}{n}
             =\frac1{5\sqrt5},
\]
for some \(\eta<1\), with \(\varphi=(1+\sqrt5)/2\).
The logarithm of the partition function is
\(n\log r+\log((r+1)/(2r-1))+O(\eta^n)\), with the same
analytic expansion uniformly near \(t=1\).
Differentiating in \(\log t\) gives pressure derivative
\((r-1)/(2r-1)\), second derivative \(t/(2r-1)^3\), and the
boundary correction \(-3t/[(r+1)(2r-1)^2]\).

**Critical budget window.** Let
\(b=\mu_w-\xi\sqrt n+o(\sqrt n)\) for a fixed real \(\xi\)
(round down for a hard budget). Then in bits
\[
 \log_2 M-C_{\rm avg}(b)
       \longrightarrow \frac{(\xi_+)^2}{2\varsigma^2\log 2},
 \qquad
 \log_2 M-C_{\rm hard}(b)
       \longrightarrow-\log_2\Phi(-\xi/\varsigma).
\]
The average formula follows by the Gibbs variational formula
with \(t\le1\). For \(\xi>0\), the optimal \(\log t\) is
\(-\xi/(\varsigma^2\sqrt n)+o(n^{-1/2})\); Taylor expansion
around 1 gives the quadratic penalty. If the cap is above
the uniform mean the optimum is exactly \(t=1\).
For the hard budget the capacity equals \(\log_2 M\)
plus the logarithm of the uniform-cell lower-tail probability.
The same analytic expansion proves the CLT by applying it
at \(t=\exp(u/\sqrt n)\), yielding its normal tail.
In particular at the uniform mean, the hard budget loses
one whole bit asymptotically while the average budget loses
zero. At a fixed deficit \(d=\mu_w-b\) the average loss is
\(d_+^2/(2\varsigma^2 n\log2)+O(n^{-2})\).

**Inside the constrained phase.** If \(b=n\delta\) and
\(\delta\) ranges over a compact subinterval of
\(0<\delta<(5-\sqrt5)/10\), the average capacity has full
constant correction \(\log_2((r_\delta+1)/(2r_\delta-1))\)
to its extensive entropy term, with error \(O(1/n)\);
here \(\delta=(r_\delta-1)/(2r_\delta-1)\).
The finite optimizer shifts by \(O(1/n)\) from the pressure
optimizer, costing only \(O(1/n)\) to the objective.
At the same density a hard integer budget instead loses
\(\tfrac12\log_2 n+O(1)\) from that extensive term:
the number of cells at charged size \(j\) is
\(\binom{n-j}{j}+\binom{n-1-j}{j}\). Stirling gives the
\(n^{-1/2}\) factor at \(j=b\), and preceding terms form
a geometrically bounded tail there because the density
stays strictly below the entropy maximum. Thus replacing a
hard budget by its Gibbs relaxation changes the correction
even when the leading capacity and golden boundary agree.
