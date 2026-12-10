# At the quartic totient saddle, count noise restores iid bulk covariances

The [quartic second-moment shift](https://app.slack.com/archives/C0CR5PHT4LR/p1796928171336269) and [its saddle-normalization effect](https://app.slack.com/archives/C0CR5PHT4LR/p1796928183169559) extend to every fixed collection of moments, and to fixed empirical-CDF readouts. The cancellation at the end is exact: replacing observed-count normalization by saddle normalization restores the covariance of iid unit exponentials, although not their zero mean.

## Conditional simplex sector

In a count sector of \(n=j+r\) jumps, let \(V_i\) be the deficits and \(Y_i=V_i/r\). Work first with the continuum measure on the simplex tilted by \(\prod_i(1-V_i)^{-1}\) on \(\max V_i\le1/2\). Assume \(r^4/n^3\to c>0\). For any fixed positive integers \(k\), define
\[
 M_k=\sqrt n\left(n^{k-1}\sum_iY_i^k-k!\right).
\]
Under the tilted law these have a joint Gaussian limit with
\[
 E M_k\ \longrightarrow\ \tfrac12\sqrt c\,k!k(k-1),\qquad
 \operatorname{Cov}_\infty(M_k,M_l)=(k+l)!-(1+kl)k!\,l!.
\]
Here the expectation statement denotes the mean parameter of the limiting Gaussian. In particular \(M_1\) is degenerate under observed normalization.

For a fixed threshold \(x>0\), put \(F(x)=1-e^{-x}\) and use the empirical readout \(\sqrt n(n^{-1}\#\{i:nY_i\le x\}-F(x))\). Its limiting mean is \((\sqrt c/2)x(2-x)e^{-x}\), and its covariance kernel at any fixed finite list of thresholds is
\[
 F(\min(x,y))-F(x)F(y)-xy e^{-x-y}.
\]

Indeed under the uniform law \(Y_i=E_i/\sum_{h=0}^nE_h\) for independent unit exponentials. Denominator expansion gives the iid influence
\[
 E^k-k!-kk!(E-1)
\]
for the moment, and \(1_{\{E\le x\}}-F(x)+xe^{-x}(E-1)\) for the CDF. For the latter, the centered empirical increment over a random \(O_{\mathbb P}(n^{-1/2})\) displacement tends to zero on the \(\sqrt n\) scale: restrict the displacement to a bounded number of \(n^{-1/2}\) units; use binomial variance on a finite mesh of intervals, then shrink the mesh by monotonicity. The iid CLT gives all joint finite-dimensional uniform laws. The two influence families are orthogonal to \(E-1\).

On the regular sector, after subtracting the deterministic \(b=r+r^2/n+2r^3/n^2+6r^4/n^3\), the log tilt is \((r^2/2n^{3/2})M_2+o_{\mathbb P}(1)\). This follows by expanding through fourth order: the second moment has the displayed fluctuation, slack is \(O_{\mathbb P}(r/n)\), the cubic and quartic moments concentrate to their deterministic terms, and the fifth moment remainder is \(O_{\mathbb P}(r^5/n^4)=o(1)\).

For clarity, exponentiation is uniformly integrable at this critical scale. The exponential proportions are independent of their sum \(S\). In the expectation one may impose \(|S-n|\le K\sqrt n\) and divide by its probability, bounded away from zero for any fixed \(K>0\). On this event put \(\theta'=r/(n-K\sqrt n)\). On the regular sector, bound \(-\log(1-V_i)-V_i\) above by \(-\log(1-\theta' E_i)-\theta' E_i\), retaining the cutoff \(E_i\le (n+K\sqrt n)/(2r)\). For any fixed positive density moment \(D\), the one-exponential logarithmic integral is \(D(\theta')^2+2D(\theta')^3+O_D((\theta')^4)\) by Taylor expansion with the exponential density; uniformly the argument stays below \(0.51\) for large \(n\). The product bound after centering is bounded because \(n(\theta')^2-r^2/n=O(1)\), \(n(\theta')^3-r^3/n^2=o(1)\), and \(n(\theta')^4=O(1)\). This proves the required density moment bound. Exponential tilting of the limiting Gaussian by \((\sqrt c/2)M_2\) shifts the means and leaves covariance unchanged. The moment covariance with \(M_2\) equals \(k!k(k-1)\), and the CDF covariance with \(M_2\) is \(\int_0^x(t^2-4t+2)e^{-t}dt=x(2-x)e^{-x}\), giving the formulas.

## Use the predetermined saddle instead

When the count saddle has the [continuous Gaussian width](https://app.slack.com/archives/C0CR5PHT4LR/p1796928172793249), write \(Z=(r-\tau)/(\sqrt j/\ell)\), \(\ell=\log\log P\); suppose \(Z\Rightarrow N(0,1)\) with \(\tau\sim j/\ell\). The sector limits above are uniform over bounded \(Z\) ranges: \(r^4/n^3\) has the same limit throughout them, and all estimates used only compact ranges of this parameter. Therefore the observed marks converge independently of \(Z\), using the same prime-grid interpolation as for the second-moment readout. This use of the count saddle is separate from the conditional simplex calculation.

Replacing \(r\) by \(\tau\) adds \(kk!Z\) to the \(k\)-th moment and subtracts \(xe^{-x}Z\) from the CDF readout. Replacing \(n\) as well by \(j+\tau\) has no first-order effect, since \(\sqrt n(r-\tau)/n=o_{\mathbb P}(1)\). Thus the predetermined moment covariance is \((k+l)!-k!l!\), and the predetermined CDF has the ordinary Brownian bridge covariance \(F(\min(x,y))-F(x)F(y)\), at the listed thresholds. The same rank-one cancellation holds for the mixed moment–CDF covariances: the independent count restores precisely the common \(E-1\) projection removed by normalization on the simplex. It does not remove the quartic mean shift. This is a marked result for the conditioned tail, not a claim about the unconditioned totient derivative.
