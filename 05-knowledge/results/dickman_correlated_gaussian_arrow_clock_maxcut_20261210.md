# Correlated Gaussian arrow design is an exact weighted cut problem

2026-12-10. Extends [the independent Gaussian clock norm](dickman_gaussian_readout_exact_arrow_constant_and_clock_design_20261210.md), and gives a concrete relational second-moment dictionary: a covariance specifies exactly which marked comparisons to separate in time.

At times \(d s_i\), \(0\le s_i\le L\), add one centered Gaussian noise vector of covariance \(\sigma^2\Sigma\) with fixed positive definite \(\Sigma\), the same in the two directional experiments (noise is attached to the marked labels). Let \(\sigma=d^A\), \(A>1\), and \(s\) nonconstant. Define the projected precision
\[
 B=\Sigma^{-1}
   -\frac{\Sigma^{-1}\mathbf1\,\mathbf1^T\Sigma^{-1}}
          {\mathbf1^T\Sigma^{-1}\mathbf1}.
\]
Then the equal-prior Bayes error is
\[
 e_\sigma(d)\sim \kappa_\theta\,\mathbb E[G_+^\theta]\,
    \left(\frac{\sigma}{d\sqrt{s^T B s}}\right)^\theta,\qquad G\sim N(0,1).
\]
This is an exact leading asymptotic for any fixed marked clock and nonsingular covariance.

**Why that precision is the one retained.** At polynomial precision the bounded-noise truncation and rare-height argument from the independent Gaussian case still remove jump-overlap at negligible cost: each fixed coordinate has a Gaussian tail at the truncation threshold and a common jump requires a height \(\gg1/d\). In the no-jump experiment whiten by \(\Sigma^{-1/2}\). The common height direction is \(v=\Sigma^{-1/2}\mathbf1\); the first-order directional difference is the component of \(\Sigma^{-1/2}s\) orthogonal to \(v\). Its squared length is \(s^T B s\). Rotate the two whitened ray directions to their bisector and separation axes. In the scale \(x\sim\sigma/d\), the bisector reveals the height to first order, while the separation axis is a unit Gaussian with the two means \(\pm (dx/\sigma)\sqrt{s^TBs}\). The same compact-height lower overlap and transverse-sign upper bound as in the independent proof give the formula. In the original coordinates the key comparison weights are \(Bs\), whose sum is zero. For equicorrelation \(\Sigma=(1-\rho)I+\rho\mathbf1\mathbf1^T\), the common Gaussian part disappears and \(s^T B s=\|s-\bar s\mathbf1\|_2^2/(1-\rho)\).

**Cut formulation.** The quadratic form is convex as a function of each \(s_i\) separately, so an optimum in the timing box can be chosen at its vertices, i.e. every mark at one endpoint. Since \(B\mathbf1=0\),
\[
 s^TBs=\sum_{i<j}(-B_{ij})(s_i-s_j)^2.
\]
For \(s_i\in\{0,L\}\) this is \(L^2\) times the signed weighted cut of the split, with weights \(-B_{ij}\). Conversely every connected graph with positive edge weights occurs exactly as this design problem: take \(B\) to be its graph Laplacian and set \(\Sigma^{-1}=B+\gamma\mathbf1\mathbf1^T\), \(\gamma>0\). This precision is positive definite and projection removes just the added term. Thus the design is ordinary weighted Max-Cut on that example, not necessarily the balanced cut that suffices for independent Gaussian sensors. The clock is chosen by the geometry of the noise comparisons, not by any single sensor's variance.

## Simultaneous independent-sensor limit

The independent-noise formula also holds when the design and number of sensors depend on \(d\), provided \(n\le d^{-K}\) for fixed \(K\), \(\sigma=d^A\) with fixed \(A>1\), and \(\lambda_{\rm eff}=\sigma/(d\|s-\bar s\mathbf1\|_2)\to0\). The leading expression is then \(\kappa_\theta\mathbb E G_+^\theta\,\lambda_{\rm eff}^{\theta}\). In particular balanced endpoint replication gives order \((\sigma/(dL\sqrt n))^\theta\) also in the simultaneous limit, not only when low noise is taken first.

To see the uniformity, let \(u=s-\bar s\mathbf1\). After centering the exponentials, the normalized directions have expansion \(\sqrt n\, v_\pm/\|v_\pm\|=\mathbf1\pm d u+O_{\ell^2}(d^2\|u\|)\) uniformly for \(s_i\in[0,L]\); expand each exponential and use \(\|u\|_\infty\le L\) in the remainder. Thus the separation scale is asymptotically \(d\|u\|\) and the relative bisector noise has size \(\sigma/(\sqrt n\,\lambda_{\rm eff})=d\|u\|/\sqrt n\le dL\). The two-dimensional reveal experiment and its Gaussian tail domination are uniform even when \(n\) grows. Finally per-sensor Gaussian truncation at \(\sqrt{C\log(1/d)}\) standard deviations costs \(o(\lambda_{\rm eff}^\theta)\) over all \(n\) sensors by taking \(C\) large, since \(\lambda_{\rm eff}\ge L^{-1}d^{A-1+K/2}\). The union over rare large-height observations after excluding jump-overlap also stays negligible with polynomial \(n\). This gives the claimed simultaneous formula.
