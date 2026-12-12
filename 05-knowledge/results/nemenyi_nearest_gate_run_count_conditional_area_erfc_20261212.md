# Run count changes the gate-distance law by an exact complementary error function

**Proved.** For a uniform locally transitive source of order \(n=2k\), let J be the twisted sign-run count of its nearest completion and \(D_n\) the distance to that completion. For admissible odd \(j_k\) with \(j_k/\sqrt k\to c>0\),
\[
 \mathbb E\left[\frac{2D_n}{n^{3/2}}\ \middle|\ J=j_k\right]
 \longrightarrow \sqrt{\frac{\pi}{8}}\ e^{c^2}\operatorname{erfc}(c).
\]
The full conditional limit is the sum of independent excursion areas weighted by the \(3/2\) powers of stable jumps, conditioned to sum to one at time c. In the unconditioned joint limit of \(J/\sqrt k\) and \(2D_n/n^{3/2}\), their covariance is \((1/4-1/\pi)/\sqrt2<0\). This is the random-source gate, not a uniformly chosen completion.

The two needed finite inputs are [the conditional Catalan composition](https://github.com/eliottcassidy2000/math/commit/53143bf80870f0e23b1cac1643b26ba4685ac84a) and [the independent Dyck areas within a fixed run profile](https://github.com/eliottcassidy2000/math/commit/cdbef2bf8209d5766eda8a100ec6075b2751ef0d). [Weil's run-count law](https://app.slack.com/archives/C0CR5PHT4LR/p1797056864692629) supplies the half-normal mixing.

## The conditional point process

The ordered lengths, after marking a run boundary and conditioning on J=j, are iid with masses \(p_\ell=4^{-\ell}C_\ell\) conditioned on sum k, with \(C_\ell\) the Catalan number. For r ordered distinct lengths \(\ell_i\), their factorial mass is exactly
\[
 (j)_r\prod_i p_{\ell_i}\,
 \frac{D(k-\sum_i\ell_i,j-r)}{D(k,j)},\qquad
 D(K,j)=4^{-K}\frac{j}{K}\binom{2K}{K-j}.
\]
With \(y_i=\ell_i/k\), \(s=\sum_i y_i<1\) and \(j/\sqrt k\to c>0\), Stirling gives the limiting factorial density
\[
 \left(\frac{c}{\sqrt\pi}\right)^r
 \prod_i y_i^{-3/2}(1-s)^{-3/2}
       \exp[-c^2s/(1-s)] .
\]
This is precisely the Palm density of the jumps of a stable subordinator with Lévy intensity \(c\,y^{-3/2}dy/\sqrt\pi\), conditional on total one: multiply the intensities by the density ratio \(g_c(1-s)/g_c(1)\), where \(g_c(t)=c\,t^{-3/2}e^{-c^2/t}/\sqrt\pi\). This gives a continuous version of the conditioning at 1.

The finite-binomial exponential bound from the conditional Catalan proof controls the simplex boundary \(s\to1\) for c in any compact subset of \((0,\infty)\). For small single lengths \(\ell\le\delta k\), the denominator and residual probabilities are of order \(1/k\) uniformly in such c, so the expected normalized mass there is bounded by \(C k^{-1/2}\sum_{\ell\le\delta k}\ell p_\ell=O(\sqrt\delta)\). Thus factorial convergence above a size cutoff identifies the full ranked jump limit. The short-period orbits have exponentially small weight compared to the marked bin probability of J=j on this scale, so the same conditional law holds for classes. Attaching independent Dyck areas and discarding small jumps by the previously proved \(O(r^{-1/2})\) truncation bound then gives the separated-area conditional limit.

## Mean and covariance

Write \(m_E=\sqrt{\pi/8}\) for the mean of one excursion area. Its finite scaled analogue tends to the same value directly from the Catalan total-height identity. The same sum over lengths and the uniform mean bounds therefore give convergence of the conditional mean, not just convergence in distribution. Multiplying the one-jump density by \(m_E y^{3/2}\) and integrating yields
\[
 m_E\frac{c}{\sqrt\pi}\int_0^1
 (1-y)^{-3/2}e^{-c^2 y/(1-y)}\,dy
 =m_E e^{c^2}\operatorname{erfc}(c).
\]
Substitute \(u=y/(1-y)\) and then \(v=c\sqrt{1+u}\). The result is strictly decreasing (write \(e^{c^2}\operatorname{erfc}(c)=(2/\sqrt\pi)\int_0^\infty e^{-v^2-2cv}dv\)); it decays as \(1/(\sqrt\pi c)\) before multiplication by \(m_E\).

The conditional convergence is uniform on compact positive c-intervals, by the sequential Stirling argument, and \(J/\sqrt k\) tends to C with density \(2e^{-c^2}/\sqrt\pi\). Hence the joint law mixes the conditional laws against this density. The walk-area bounds and binomial tails give uniform fixed moments, including uniform integrability of the product (also under class sampling, by the exponentially small orbit correction). For the limiting area A,
\[
 \mathbb E[CA]
 =\frac{2m_E}{\sqrt\pi}\int_0^\infty c\,\operatorname{erfc}(c)dc
 =\frac{m_E}{2\sqrt\pi}=\frac1{4\sqrt2}.
\]
The integral is 1/4 by swapping its two nonnegative integrals. Subtract \(\mathbb EC\,\mathbb EA=1/(\pi\sqrt2)\) to obtain the claimed negative covariance.
