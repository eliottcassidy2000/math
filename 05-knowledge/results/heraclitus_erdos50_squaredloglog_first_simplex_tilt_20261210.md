# The first marked tilt at the squared-log-log totient saddle

The [discrete Gaussian jump-count law](https://github.com/eliottcassidy2000/math/commit/a64974ae7dcb86dda4790f28c7337e29daced805) has \(n=j+r\) visible jumps, deficit budget \(r\), and \(r/\sqrt n\to\sqrt c>0\) at \(j/(\log\log P)^2\to c\). It retains the order-one factor \(\exp(r^2/n)\) in the branch count. The following identifies the next correction and the actual marks that produce it. This is a result for the conditioned Bernoulli tail, not a derivative theorem for Erdős #50.

Let \(\mu_n\) be uniform on the simplex \(\{V_i\ge0:\sum_{i=1}^n V_i\le r\}\), with \(V_0=r-\sum_i V_i\), and let \(\nu_n\) have density proportional to \(W=\prod_{i=1}^n(1-V_i)^{-1}\) on the regular sector \(\max_i V_i\le1/2\) (zero elsewhere). The original low-jump sectors are exponentially negligible at this saddle by the cited prime and simplex comparison. Write
\[
 B_n=\sqrt n\left(\frac{n\sum_{i=1}^n V_i^2}{r^2}-2\right),
 \qquad S_n=nV_0/r .
\]
Then, in \(L^1(\mu_n)\),
\[
 \sqrt n\left(\frac{d\nu_n}{d\mu_n}-1\right)
 =\frac{r^2}{2n}B_n-\frac r{\sqrt n}(S_n-1)+o_{L^1}(1).
\]
Under \(\mu_n\), \((B_n,S_n)\) tends to an independent pair \((Z,E)\) with \(Z\sim N(0,4)\) and \(E\sim\mathrm{Exp}(1)\). Thus
\[
 \sqrt n\,d_{\mathrm{TV}}(\nu_n,\mu_n)\longrightarrow
 \tfrac12 E\left|\tfrac c2 Z-\sqrt c(E-1)\right|.
\]
Unlike the fixed-budget first correction, which uses only slack, this regime also tilts the Gaussian bulk. More generally every bounded continuous test of the two marks has a first difference of expectations given by its covariance with this displayed limiting score.

## Expansion and normalization

Set \(Y_i=V_i/r\) for \(0\le i\le n\); they have the Dirichlet \((1,\ldots,1)\) law or, equivalently, \(Y_i=E_i/\sum E_k\) for independent unit exponentials. The quadratic mark has the centered iid influence \(E_i^2-4E_i+2\), by expanding the denominator in \(n\sum Y_i^2\). Its variance is 4, and the extra \(E_0\) affects the denominator by \(O_{\mathbb P}(1/n)\) but gives the slack limit. This gives the asserted joint limit. The same expansion gives bounded fixed moments of \(B_n\) and \(S_n\), and \(E B_n=O(n^{-1/2})\), \(E S_n=n/(n+1)\).

On the regular sector, the Taylor expansion is
\[
 \log W
 = r-rY_0+\frac{r^2}{2}\sum_{i=1}^nY_i^2
          +\frac{r^3}{3}\sum_{i=1}^nY_i^3
          +O\!\left(r^4\sum_{i=1}^nY_i^4\right).
\]
Uniformly for \(r/\sqrt n\) in a compact subset of \((0,\infty)\),
\[
 \left\|\sum_{i=1}^nY_i^3-\frac6{n^2}\right\|_4=O(n^{-5/2}),
 \qquad
 \left\|\sum_{i=1}^nY_i^4\right\|_4=O(n^{-3}).
\]
For example, expand \(\sum E_i^k/(\sum E_h)^k\) about \(\sum E_h=n\) on \(n/2\le\sum E_h\le 2n\), using the fourth-moment bound for sums of centered iid variables with fixed moments. The gamma-tail complement is exponentially small and the \(Y\)-power sums there are bounded by 1. These estimates also justify the quadratic mark moment bound.

With \(b_n=r+r^2/n+2r^3/n^2-r/n\), this gives
\[
 \sqrt n(\log W-b_n)
 =\frac{r^2}{2n}B_n-\frac r{\sqrt n}(S_n-1)+o_{L^4}(1)
\]
on the regular sector. To exponentiate in \(L^1\), write \(H=\log W-b_n\) there. The negative exponential has bounded second moment since \(H\ge-rY_0-O(1)\) and the beta marginal has bounded \(E e^{2rY_0}\). The positive exponential has bounded second moment by the truncated exponential moment proof in the squared-log-log simplex estimate: \(\log W-r\le C\sum V_i^2\) on this sector, and the gamma-normalized product estimate applies to any fixed multiple of that quadratic bound. Hence
\[
 E|e^H-1-H|\ll\|H\|_4^2\,\big(1+\|e^H\|_2+\|e^{-H}\|_2\big)=O(n^{-1}).
\]
Under the uniform law the omitted sector has probability at most \(n\exp(-n/(2r))\). It does not change the displayed \(L^1\) scale. The marks' means show that \(E W=e^{b_n}(1+o(n^{-1/2}))\) for the truncated weight. Dividing by this mean proves the density expansion and its total-variation conclusion.

In particular the continuum branch weight relative to its old factor \(e^{r+r^2/n}\) is
\[
 1-\frac r n+\frac{2r^3}{n^2}+o(n^{-1/2}).
\]
The arithmetic mesh and small-jump displacements in the squared-log-log comparison are smaller than \(n^{-1/2}\) relative to this branch, so the same scalar correction applies to its branch weight. The total-variation statement above compares two **continuum** laws, not a discrete prime process with a continuous law; for actual prime marks the comparison is through the common grid.
