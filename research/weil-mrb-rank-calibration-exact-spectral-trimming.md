# A rank budget for calibrating the MRB Legendre bank

Extend [Lagrange's best scalar fit](https://github.com/eliottcassidy2000/math/blob/780a58f808fe20edddea09a358f377ffe932a64a/research/lagrange-mrb-best-isotropic-calibration-and-smoothed-tv.md). The target is the **linear** Legendre prime-sign bank and its Gaussian surrogate, not the original nonlinear MRB twist.

**Result.** Let \(L=\log P\), \(r/L^2\to\lambda\in(0,\infty)\), and allow a covariance fit of the form \(cI+R\succ0\) with arbitrary symmetric \(R\) of rank at most \(k\), with \(1-k/r\to\alpha\in[0,1]\). Put \(Q(u)=2\log\sin(\pi u/2)\) and, for \(\alpha>0\), \(\bar Q_\alpha=\alpha^{-1}\int_{1-\alpha}^1Q(u)\,du\). The optimal surrogate TV limit is
\[
 2\Phi\left(\sqrt{\frac{\lambda}{8}\,
           \int_{1-\alpha}^1(Q(u)-\bar Q_\alpha)^2\,du}\right)-1
\]
with zero at \(\alpha=0\). Correcting the bottom \(k\) covariance eigenvalues individually and fitting one scalar to the rest is asymptotically optimal. In particular \(o(r)\) arbitrary directions cannot improve the best scalar limit, and leaving any positive fraction scalar retains nonzero separation. The same optimal limit holds after adding a common vanishing Gaussian read-noise that dominates the coupling error. Without noise only a lower bound for the actual prime bank is asserted.

## 1. Finite rank reduction, for every positive definite target

Let \(S\) be an arbitrary positive definite covariance, \(B=cI+R\succ0\), and let \(k_+,k_-\) count the positive and negative eigenvalues of \(R\). Write \(R=R_+-R_-\) with both parts positive semidefinite. For \(t>1\), intersect the positive spectral subspace of \(S-tcI\) with \(\ker R_+\). There, \(S-tB\) is strictly positive, so
\[
 n_+(S-tB)\ge n_+(S-tcI)-k_+ .
\]
For \(0<t<1\), the negative subspace intersected with \(\ker R_-\) gives \(n_-(S-tB)\ge n_-(S-tcI)-k_-\). These inertia inequalities bound the ordered extreme eigenvalue ratios of \(B^{-1/2}SB^{-1/2}\) away from one on each side: after deleting the \(k_+\) largest ratios above one and the \(k_-\) smallest below one from \(S/c\), the remaining above-one ratios are no larger than the corresponding extremes of the generalized spectrum, and the remaining below-one ratios are no smaller.

After whitening by \(B\) and diagonalizing, project onto the relevant extreme coordinates. Each can be moved toward ratio one by the same Gaussian channel under both hypotheses, \(x\mapsto a x+\sqrt{1-a^2}\,G\) with independent standard \(G\) and \(a\in[0,1]\). This fixes the reference standard normal and realizes every intermediate variance ratio toward one. Total variation cannot increase under the channel. Therefore the best fit for fixed \(c,k_+,k_-\) is achieved by a commuting fit: set \(B=S\) on the indicated extreme eigenlines of \(S\), and \(B=cI\) on the rest. If a side has fewer nontrivial eigenvalues than its budget, only the available ones are corrected. This gives an exact finite-dimensional reduction, not a quadratic approximation, and does not assume the original correction commutes with \(S\).

## 2. The covariance spectrum converges in squared transport

Set \(H=L(S-I)\) for the true prime covariance \(S\). Its empirical eigenvalue measure tends in \(W_2\) to the law of \(\log U\), where \(U\) is arcsine on \([0,1]\). Here is the needed spectral strengthening of [Gauss's moment proof](https://github.com/eliottcassidy2000/math/blob/a089e76dddf6f360c4239cf074c46178eef945d2/research/gauss-mrb-exact-gaussian-threshold-log-squared.md). The same weighted Hilbert--Schmidt estimates give
\[
 r^{-1/2}\|H-\Pi_r(\log u)\Pi_r\|_{\rm HS}=o(1).
\]
For each fixed polynomial \(f\), normalized spectral moments of \(\Pi_r f\Pi_r\) converge to the arcsine moments of \(f\): powers of its multiplication matrix differ from the compression of the corresponding power only in a bounded-rank boundary, since the matrix has fixed bandwidth. The uniform spectral bound for fixed \(f\) gives convergence in \(W_2\). Approximate \(\log u\) in \(L^2\) of arcsine by polynomials. The uniform kernel bound in Gauss's proof controls the normalized Hilbert--Schmidt error of the compressions by the approximation error. The eigenvalue matching inequality for Hermitian matrices then proves the asserted \(W_2\) limit.

For a scalar \(c=1+b/L\) with \(b\) bounded, every uncorrected ratio differs from one by \(o(1)\) uniformly, and its squared deviation is \((h_i-b)^2/(L^2 c^2)\) where \(h_i\) is the corresponding eigenvalue of \(H\). On any subsequence where the sum of squared deviations tends to \(V\), the [Gaussian likelihood limit](https://github.com/eliottcassidy2000/math/blob/414e3d30e320d2e7af83413c4ec747d3081976b2/research/riemann-mrb-gaussian-tv-profile-and-prime-quadratic-test.md) is \(2\Phi(\sqrt{V/8})-1\). These sums are uniformly bounded for bounded \(b\). When \(\alpha>0\), unbounded \(L(c-1)\) cannot improve the fit: for the commuting optimizer a positive fraction of uncorrected coordinates has bounded \(|h_i|\), by spectral tightness. Their squared-radius mean under \(S\) is their count times \(1+O(1/L)\), versus their count times \(c\) under the fit. Their standard deviations are \(O(\sqrt r)\) and \(O(c\sqrt r)\), respectively. If \(L|c-1|\to\infty\), the gap divided by the sum of these deviations tends to infinity, so TV tends to one on such a subsequence.

Minimizing the squared deviation for each bounded \(b\) amounts to retaining the \(r-k\) values nearest \(b\). This is one of the two-sided trims admitted by the finite Gaussian result. The limiting problem is to choose a submeasure of mass \(\alpha\) dominated by the law of \(\log U\), and minimize \(\int(x-b)^2\,d\mu'(x)\). The convergence of the trimmed minimum follows directly from \(W_2\): for a coupling of two laws, push a randomized choice of mass \(\alpha\) from one coordinate to the other. Minkowski shows that the square roots of their trimmed second moments differ by at most the coupling's \(L^2\) distance, uniformly in \(b\). The small change in \((r-k)/r\) is harmless by continuity of the integral of the squared-distance quantile, uniformly on bounded \(b\) by its square-root Lipschitz bound. At \(\alpha=0\), \(b=0\) and this same trimming argument give limit zero directly.

## 3. Optimal trim and the fifth-power endpoint

The quantile \(Q(u)=2\log\sin(\pi u/2)\) is strictly increasing and concave. A submeasure of uniform quantile mass \(\alpha\) has inverse-CDF positions \(u(v)\), \(0<v<\alpha\), satisfying
\[
 u(v)\le1-\alpha+v,\qquad u(v_2)-u(v_1)\ge v_2-v_1 .
\]
These follow from domination by Lebesgue: the mass between two positions and the mass remaining to their right cannot exceed their interval lengths. Since \(Q\) is concave increasing, the spread \(Q(u(v_2))-Q(u(v_1))\) is no smaller than the spread at the right-aligned positions \(1-\alpha+v_1,1-\alpha+v_2\). The variance about the optimal center is the average of squared pairwise differences divided by two. Hence the optimal submeasure takes the rightmost quantile interval and its center is the mean \(\bar Q_\alpha\). This proves the displayed profile. At \(\alpha=1\) the integral is \(\pi^2/3\), recovering the best scalar fit. As \(\alpha\downarrow0\), it is \(\pi^4\alpha^5/180+O(\alpha^7)\), by \(Q(1-t)=-(\pi^2/4)t^2+O(t^4)\).

For the actual prime-sign bank, take the same vanishing Gaussian smoothing as in Lagrange's scalar comparison, with coupling error \(o(\tau_P)\) for noise standard deviation \(\tau_P\). The TV error from replacing the smoothed prime bank by its smoothed surrogate is \(o(1)\) uniformly over the comparison fits, by the triangle inequality. The surrogate's covariance and reference both acquire \(\tau_P^2 I\); the preceding spectral calculation is unchanged when centered at \(1+\tau_P^2\). The optimizing fits remain positive before adding noise. This proves the noisy statement and, by data processing, the lower bound for unsmoothed TV, without claiming an unsmoothed upper bound.
