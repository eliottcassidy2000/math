# The closed-path crossover is a Mellin readout of the stable bridge range

December 10, 2026. Companions: [uniform mesoscopic stable seam](stable_jump_uniform_mesoscopic_one_two_jump_bridge_20261210.md), [critical stable exponents](stable_jump_critical_seam_inversion_schatten_tower_20261210.md), [first reflected correction](stable_reflection_crossover_first_large_parameter_correction_20261210.md).

For the symmetric stable compression with \(0<\alpha<2\), set \(N=T^\alpha\), \(w=1-\lambda/N\), \(D_T(w)=\det(1-wP_T)\), and subtract the *actual moving* bulk and infinite-window seam:
\[
F_T(\lambda)=-\log D_T(w)-T p_1(0)\operatorname{Li}_{1+1/\alpha}(w)+S(w),
\quad S(w)=\sum_{n\ge1} w^n B_n/n.
\]
This normalization is different from normalizing by the critical determinant and deleting a finite list of trace powers. Here it keeps exactly the correction for ordinary closed paths that reach across the two ends. Locally uniformly on \(\Re\lambda>0\),
\[
F_T(\lambda)\longrightarrow F(\lambda)=\int_0^\infty e^{-\lambda u}\,d(u)\,\frac{du}{u},
\qquad d(u)=p_1(0)\mathbb E\big[(R-u^{-1/\alpha})_+\big],
\]
where \(R\) is the full unit-time *bridge* range. In particular \(F\) is strictly completely monotone on the positive axis, and
\[
\begin{split}
F(\lambda)&\sim\frac{c_\alpha^2}{2\alpha(1+2\alpha)\lambda^2}
&&(\lambda\to\infty),\\
F(\lambda)&=\frac{\alpha}{4}\log(1/\lambda)+C_\alpha+o(1)
&&(\lambda\downarrow0).
\end{split}
\]
Here \(C_\alpha=\int_0^\infty(d(u)-(\alpha/4)1_{u\ge1})du/u-(\alpha/4)\gamma\).

The connection to the relational readout is exact, not just asymptotic. With \(V=\sup_{t\in[0,1]}|2X_t-X_1|\) on the unconditioned unit-time walk, the reflected log remainder in the same normalization tends to
\[
G(\lambda)=\frac12\int_0^\infty e^{-\lambda u}\Pr(V>u^{-1/\alpha})\,du/u.
\]
Their Mellin transforms are
\[
\begin{aligned}
\mathcal M F(s)&=\frac{\Gamma(s)p_1(0)}{s(1+\alpha s)}\mathbb E[R^{1+\alpha s}],
&0<\Re s<2,\\
\mathcal M G(s)&=\frac{\Gamma(s)}{2s}\mathbb E[V^{\alpha s}],
&0<\Re s<1 .
\end{aligned}
\]
Thus a vertical Mellin line reconstructs, respectively, a power-biased bridge range distribution and a power-biased unconditioned marked range distribution (divide out the known factors, then Fourier-invert in log range). The two-jump versus one-jump distinction gives a whole extra unit of Mellin strip. The ratio \(F/G^2\) tends to \(\alpha/[2(1+2\alpha)]\) at large positive \(\lambda\), independent of the intensity coefficient.

## Proof

The ordinary Fredholm trace identity is \(F_T=\sum_{n\ge1}(1-\lambda/N)^n d_n(T)/n\). For \(n/N\to u>0\), scaling gives \(d_n(T)=p_1(0)\mathbb E[(R_n^{(1)}-(n/N)^{-1/\alpha})_+]\). The sampled bridge ranges \(R_n^{(1)}\) converge almost surely to \(R\) on a single càdlàg bridge: fine equal meshes approximate every time strictly before the endpoint from the right and include the endpoint. The uniform \(x^{-1-2\alpha}\) range-density bound proved in the mesoscopic note ensures uniform integrability. The threshold is Lipschitz in the expectation, hence convergence is uniform when \(n/N\) stays in a compact subset of \((0,\infty)\). Use the bounds \(d_n(T)\le C\min((n/N)^2,1)\) and \(|1-\lambda/N|^n\le e^{-\delta n/N}\) for \(\lambda\) in each compact of the right half-plane and \(N\) sufficiently large; the Riemann sums converge there. The reflected probabilities use the same mesh convergence at continuity thresholds; the exceptional thresholds form a countable set. Step-function interpolation and the bound \(e_n(T)\le C\min(n/N,1)\) give ordinary dominated convergence for their Riemann sums as well.

The mesh-uniform asymptotic of the mesoscopic note passes to the continuous bridge by taking nested dyadic meshes. The event that the supremum exceeds \(x\) is the increasing union of mesh events, so the two-jump coefficient carries over with \(1-1/n\) replaced by one. Integration of the bridge tail gives \(d(u)\sim c_\alpha^2u^2/[2\alpha(1+2\alpha)]\) as \(u\downarrow0\). The same passage for the reflected maximum gives \(\Pr(V>u^{-1/\alpha})/2\sim (c_\alpha/\alpha)u\). Rescale the Laplace integrals; the bounds above prove both large-parameter equivalences. At the other end, \(d(u)\to p_1(0)\mathbb ER=\alpha/4\) by the critical stable bridge calculation, with deficit at most \(p_1(0)u^{-1/\alpha}\) by clipping. Subtract the limiting step function and use \(\int_1^\infty e^{-\lambda u}du/u=-\log\lambda-\gamma+o(1)\). Strict complete monotonicity follows by differentiating the positive Laplace integral. For Mellin, integrate first in \(\lambda\), giving \(\Gamma(s)u^{-s}\); next change \(x=u^{-1/\alpha}\). The integral of \((R-x)_+ x^{\alpha s-1}\) is \(R^{1+\alpha s}/[\alpha s(1+\alpha s)]\), while the integral of \(1_{V>x}x^{\alpha s-1}\) is \(V^{\alpha s}/(\alpha s)\). The tails and the large-\(u\) bounds give the stated absolute-convergence strips. This proves the crossover formulas for the comparison kernel; it does not assert positivity of the arithmetic Weil form.
