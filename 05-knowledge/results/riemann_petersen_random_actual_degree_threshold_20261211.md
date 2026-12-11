# At the random Petersen threshold, larger repairs are absent

In the [Poisson minimum-repair window](https://github.com/eliottcassidy2000/math/commit/8abfe7935bd4166d30ff6caf693414db5dd0e761), *all* degree-\(m\) norm selectors come from minimum-size repairs with probability tending to one. In particular the previous limit \(1-\exp(-e^{-x})\) is the actual degree-saving probability, not only a sufficient event.

Let \(Q\) be elliptic on a binary space of dimension \(2m\), \(b=2^{m-2}\), and independently delete each mark with probability \(p=\exp[-(\log N+x)/b]\), where \(N\) counts the minimum patches. The exact product for \(N\) gives the more precise estimate
\[
\log_2 N=\tfrac12m^2+\tfrac32m+O(1).
\]
Only \(m\)-dimensional kernels need to be considered, since every larger avoiding kernel contains one.

For a proposed \(m\)-space \(W\), let \(2s\) denote its polar rank. The weight formulas imply that unless \(W\) is a minimum repair, its marked weight is at least \(3b/2\). Uniformly, its weight is also at least \(2b(1-2^{-s})\).

For small polar rank, count \(W\) by its radical \(R\), a symplectic-isotropic \((m-2s)\)-space for the polar form (not necessarily totally singular for the quadratic). The number of isotropic \(r\)-spaces for a nondegenerate symplectic form in dimension \(2m\) is at most
\[
 C\,2^{2mr-\frac32r^2+\frac12r}.
\]
Indeed count ordered bases with at most \(2^{2m-i}\) choices at stage \(i\), then divide by \(|\mathrm{GL}_r(2)|\asymp 2^{r^2}\). Now \(W/R\) is a \(2s\)-space in \(R^\perp/R\) of dimension \(4s\), giving at most \(C\,2^{4s^2}\) choices. Consequently there are at most \(C'\,2^{m^2/2+2ms-2s^2+m/2-s}\) such \(W\). For \(s\le m/16\), summing over ranks and applying the nonminimum weight lower bound gives expected count at most
\[
 O(m)\,2^{(5/8)m^2+O(m)}\,p^{3b/2}
 = 2^{-m^2/8+O(m+\log m)}.
\]

For \(s>m/16\), simply count at most \(C\,2^{m^2}\) possible \(m\)-spaces. Each succeeds with probability at most \(p^{2b(1-2^{-m/16})}=2^{-m^2-3m+O(1)}\) for fixed \(x\), so the expected number is \(O(2^{-3m})\). By the union bound both classes vanish. This keeps the \(\tfrac32m\) term in \(\log_2 N\); retaining just its quadratic-order coefficient would not settle the high-rank comparison.

Thus the minimizing Petersen kernels are not merely best pointwise: they govern the sharp random threshold for gaining one degree. This concerns the independent binary deletion model, not a distribution of arithmetic marks.
