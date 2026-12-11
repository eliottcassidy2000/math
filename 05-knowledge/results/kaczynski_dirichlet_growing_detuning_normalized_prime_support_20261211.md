# Growing detuning beyond log X: keep the exact one-height prime mass

2026-12-11. Extend [Euler's simultaneous deterministic support estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796993152903909) and [the fixed-detuning primitive formula](kaczynski_dirichlet_three_height_detuning_monotone_cutoff_20261211.md). In the same three-height first-prime-power model, normalize the height support by the exact unrotated prime mass \(S_X=\sum_{p\le X}p^{-1/2}\), rather than the leading \(2\sqrt X/\log X\). For \(d\to\infty\), \(d^2=o(h)\), and the effective prime-equidistribution range made precise below, the optimized normalized support is
\[
 C_X=C(\infty)+\frac{\kappa}{d}+o(1/d),\qquad
 \kappa=\max_\alpha F_{1/3}(\alpha)>0.
\]
There is **no restriction \(d=o(\log X)\)**: for example \(d=\exp((\log X)^{1/4})\) and \(h=d^3\) are allowed. With the leading scalar normalization instead, retain the factor \(S_X\log X/(2\sqrt X)\) in front of the entire expression. A leading-order replacement of that factor would genuinely lose the \(1/d\) term in some of these ranges. This is deterministic support, not a simultaneous probability or zero result.

## Average the fast angle, then center the slow one

Let \(L=\log X,\ s=\frac12\log(X/p)\), and truncate at \(s=L/8\) (equivalently \(p\ge X^{3/4}\)). Truncated tail mass relative to \(S_X\) is \(O(L X^{-1/8})\), even with a trivial bound on small primes. Let
\[
 w_L(s)=\frac{e^{-s}}{1-2s/L},\quad 0\le s\le L/8,\qquad
 Z_L=\int_0^{L/8}w_L(s)\,ds=1+O(1/L).
\]
Prime partial summation replaces the normalized sum by the integral with weight \(w_L/Z_L\), before removing either angle. The error is \(O((1+h+d)e^{-c\sqrt L})\) for an absolute \(c>0\) from the classical effective prime estimate, uniformly in alignment and unit-total nonnegative weights: the multiplier has bounded magnitude and variation at most a constant times \(h+d\) per unit of log-radius. It suffices to require \(d(1+h+d)e^{-c\sqrt L}\to0\). This is the usual effective prime range with enough slack for the displayed second scale. A fixed phase at \(X\) has no effect on optimization.

The first (fast) angle has speed \(2h+d\) in \(s\). Freeze the other phase and the smooth radial weight over one fast period. The integrated error is \(O((1+d)/h)\), uniformly by the Lipschitz bound for the norm, the uniformly integrable derivative of \(w_L\), and the uniform truncation boundary. By \(d^2=o(h)\) it is \(o(1/d)\). After the fast average, reflection allows the equal-outer-weight minimization as in the fixed-detuning theorem, up to this same uniform error.

For fixed \(x\), split \(g_x(\alpha)=\overline g_x+F'_x(\alpha)\) with \(F_x\) the mean-zero periodic primitive. Keeping the true normalization means the constant Fourier mode integrates to **exactly** \(\overline g_x\). On the other modes, integrate by parts:
\[
 \frac1{Z_L}\int_0^{L/8} w_L(s) F'_x(\alpha-ds)\,ds
   =\frac{F_x(\alpha)}{d Z_L}+O(d^{-2}+e^{-L/8}/d).
\]
Indeed the endpoint at \(s=0\) has \(w_L(0)=1\), and a second bounded periodic primitive of \(F_x\) handles the term with \(w'_L\). The \(L^1\) norm of \(w''_L\) and endpoint derivative are bounded independently of \(L\). Thus, uniformly, the only normalization change to the angular correction is relative \(O(1/L)\), not an additive \(O(1/L)\) in the support. Minimize over \(x\), using the strict mean minimum and positive curvature at \(x=1/3\), then maximize over phase: this gives precisely \(\kappa=\max_\alpha F_{1/3}(\alpha)\). No limit in \(d\) was taken before the prime limit.


## Combine both improvements

[Shannon's quadratic fast-phase estimate](https://github.com/eliottcassidy2000/math/commit/cabbf9dc41ee4629d9af1690fb8290f2b0b93d91) can be applied without replacing this exact radial weight. On the truncated interval use the positive decomposition
\[
 \frac{e^{-s}}{1-2s/L}
   =\int_0^\infty e^{-v}e^{-(1-2v/L)s}\,dv .
\]
Omitting \(v>L/4\) contributes \(O(e^{-3L/16})\) to the integrated mass, since \(1-2s/L\ge3/4\). For the remaining \(v\), the rate \(1-2v/L\) is between \(1/2\) and 1; extending the \(s\) integration to infinity costs \(O(e^{-L/16})\). After rescaling \(s\), Shannon's bound \(O(1/h+(d/h)^2)\) holds with one uniform constant for all the retained exponential rates. Integrating that bound against \(e^{-v}dv\) and using \(Z_L\asymp1\) proves the same estimate for the exact normalized weight. Consequently the combined conditions are \(d^{3/2}=o(h)\) and the prime slack above, still **without** \(d=o(\log X)\). For example \(d=\exp((\log X)^{1/4})\) and \(h=d^{7/4}\) now suffice. Neither improvement has to be traded away to keep the other.
