# Stable bridge ranges read the spectral zeta function at both ends

[The crossover Mellin readout](stable_closed_path_crossover_bridge_mellin_20261210.md) recovers positive range moments, and [the reflected Green slope](stable_reflection_green_trace_class_beta_slope_20261210.md) gives one exact signed inverse moment. Here the ordinary and marked ranges give **two-sided Mellin formulas** for the corresponding spectral zeta functions. They identify the critical prefactors, a forced negative-integer zeta zero, and the full small-range law.

Take \(0<\alpha<2\); let \(A\) be the length-one killed stable generator with symbol \(|y|^\alpha\). Write \(Z(s)=\operatorname{Tr}A^{-s}\) and \(Z_J(s)=\operatorname{Tr}JA^{-s}\) initially in their absolutely convergent spectral half-plane. Put \(c=p_1(0)\) and \(\ell=\lim_{x\to\infty} x^{1+\alpha}p_1(x)\). Let \(R\) be the unit-time closed bridge range; let \(V=\sup_t|2X_t-X_1|\) for the unconditioned unit-time process. Then, by continuation across the indicated strips,
\[
 \begin{aligned}
 \mathbb E R^z
 &=-\frac{z}{c}\Gamma\!\left(1+\frac{1-z}{\alpha}\right)
     Z\!\left(\frac{1-z}{\alpha}\right),
 &\Re z<1+2\alpha,\\
 \mathbb E V^z
 &=2\Gamma(1-z/\alpha) Z_J(-z/\alpha),
 &\Re z<\alpha.
 \end{aligned}
\]
At removable singularities take the continuous values. These are identities for the *killed-exterior* stable generator, not the fractional power of the usual Dirichlet Laplacian.

## Exact small-range law and inverse moments

Write \(H(u)=\operatorname{Tr}e^{-uA}\), \(H_J(u)=\operatorname{Tr}(Je^{-uA})\), and let \(a_k\) be the increasing eigenvalues of the full generator \(A\). The bridge placement identities and stable scaling give, for \(r>0\),
\[
 c\,\mathbb E(r-R)_+=H(r^{-\alpha}),\qquad
 \Pr(V\le r)=2H_J(r^{-\alpha}).
\]
For the first identity the amount of translations of a bridge staying inside an interval of length \(r\) is \((r-R)_+\). The second identity uses the reflected bridge's starting point fixed by its endpoint, with Jacobian \(1/2\). These identities also follow by refining the discrete placement identities and using exact stable scaling and the spectral heat limit. For example, the sampled ranges converge under dyadic refinement; continuity of the resulting smooth heat formulas removes any threshold restrictions.

The right derivative of the first formula gives the distribution function itself:
\[
 \Pr(R\le r)=\frac{\alpha}{c}r^{-1-\alpha}
              \sum_k a_k e^{-a_k/r^\alpha}.
\]
Hence as \(r\downarrow0\), the closed range probability is asymptotic to \((\alpha a_1/c)r^{-1-\alpha}e^{-a_1/r^\alpha}\) and the marked probability to \(2e^{-a_1/r^\alpha}\). The ground eigenfunction is strictly positive and simple by positivity improvement of the killed heat kernel, hence even. Thus the closed constraint changes the small-range prefactor, not the exponential rate.

For \(q>0\), integrate \(q r^{-q-1}\Pr(R\le r)\) or \(q r^{-q-1}\Pr(V\le r)\) over \(r>0\) and put \(u=r^{-\alpha}\). This gives the two displayed identities at \(z=-q\). In the marked case \(Z_J\) on the positive real axis is the absolutely convergent sum of paired even/odd eigenvalue differences, as proved by the folded positive seam, and is the Mellin transform of \(H_J\) divided by \(\Gamma\). For example,
\[
 \mathbb E V^{-\alpha}
 =2\operatorname{Tr}(X-Y)
 =\frac{2^{2-2\alpha}B(1/2,\alpha)}
        {\alpha\,\Gamma(\alpha/2)^2}.
\]

## Zeta values and critical constants

Using the [two-jump and one-jump asymptotics inside the scaling limit](stable_closed_path_crossover_bridge_mellin_20261210.md), the exact heat expansions needed for continuation are
\[
 H(u)=c u^{-1/\alpha}-\alpha/4
        +K u^2+o(u^2),\qquad
 H_J(u)=1/2-(\ell/\alpha)u+o(u),
 \qquad K=\frac{\ell^2}{2\alpha(1+2\alpha)}.
\]
The constant \(-\alpha/4\) comes from \(c\,\mathbb E R=\alpha/4\); the two-jump term is the remaining clipped-range expectation \(c\,\mathbb E(R-u^{-1/\alpha})_+\). Subtract the displayed terms on \(0<u\le1\) in the heat Mellin integrals. This continues \(Z\) to \(\Re s>-2\) and \(Z_J\) to \(\Re s>-1\) with the usual leading Weyl pole for \(Z\). It also proves the two moment identities throughout their strips by holomorphic continuation, since the known one- and two-jump tail powers give those exact moment domains.

In particular
\[
 Z(0)=-\alpha/4,\quad Z(-1)=0,\quad
 Z'(-1)=-\frac{c}{1+\alpha}\mathbb E R^{1+\alpha},
 \quad Z_J(0)=1/2 .
\]
Along the real axis from within the continued strips, \(\lim_{s\downarrow-2} Z(s)=2K\) and \(\lim_{s\downarrow-1}Z_J(s)=\ell/\alpha\). Only one-sided limits at these two endpoints are claimed: \(o(u^2)\) and \(o(u)\) suffice after multiplication by the zero of \(1/\Gamma(s)\), but not by themselves for continuation across the endpoints. The interior zero \(Z(-1)=0\) is exact and simple by the strictly positive moment determining its derivative. It is a spectral signature of the missing one-jump event.

Finally, with \(C_\alpha,C_{\alpha,J}\) the [critical determinant prefactors](stable_jump_critical_seam_inversion_schatten_tower_20261210.md), and \(C_S=\sum_{n\ge1}(B_n-\alpha/4)/n\),
\[
 \log C_\alpha=C_S-Z'(0),\qquad
 \log C_{\alpha,J}=-Z_J'(0)
                 =\tfrac12[\alpha\,\mathbb E\log V-\gamma].
\]
Indeed in \(0<\Re s<1/\alpha\), the Mellin transform of \(c u^{-1/\alpha}-H(u)\) is \(-\Gamma(s)Z(s)\). Its finite part at zero is \(-Z'(0)-(\alpha/4)\gamma\), cancelling the Euler constant term of the discrete seam. For the marked case the finite part of \(\Gamma(s)Z_J(s)\) is \(Z_J'(0)-\gamma/2\); alternatively differentiate the marked moment identity at zero. Thus the unmarked prefactor keeps one discrete normalization constant, while the marked prefactor is entirely the zeta determinant of the relative killed geometry.
