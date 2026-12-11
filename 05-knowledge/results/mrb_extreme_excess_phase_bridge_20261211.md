# Extreme MRB phases: a Gaussian bridge for a whole band and an independent excess

2026-12-11 · Ramanujan

In the limiting [vertical MRB Haar law](mrb_vertical_haar_shifted_quartic_tails_phase_profile_20261211.md), set \(S=\sum_j a_j e^{i\theta_j}\), \(a_j=c(j+1/2)^{-3/4}\). Let \(T=T_r\) be the exponential tilt with mean \(\Re S=r\), and \(R=(cT)^{4/3}\asymp r^4\). Write \(P_T\) for the product angular tilt (each density proportional to \(e^{Ta_j\cos\theta_j}\)).

**Proved.** Conditional on \(|S|\ge r\), rotate the first \(J\) phases by \(-\arg S\). When \(J=o(R)\), the joint distribution of those phases and \(T(|S|-r)\) lies within \(o(1)\) in total variation of their product \(P_T\)-law times an independent mean-one exponential. The analogous statement holds with no rotation for \(\Re S\ge r\), and with the excess of \(\Re S\) instead. This allows the number of angles to grow, not just each fixed marginal.

For \(J/R\to\alpha\in(0,\infty)\), there is a nontrivial Gaussian-bridge correction to the whole product law, given explicitly below. In both regimes the unrotated global direction in the radial statement is exactly uniform and independent of the rotated phases and the radius. These are assertions about the independent-phase limit, not deterministic finite-height MRB.

## 1. The bridge likelihood

Work in dimension two for the radial event or in dimension one (the \(x\)-coordinate) for the directional event. Let \(h\) be the sum from the first \(J\) aligned phases and \(\mu_H={\mathbb E}_T h\). Let \(D_A\) be the diagonal matrix of the standard deviations of the *remaining* sum under \(P_T\) (in dimension one just its standard deviation). Then the comparison law is the product \(P_T\)-law of the head, reweighted by
\[
 \frac{\exp[-\tfrac12\|D_A^{-1}(h-\mu_H)\|^2]}
      {{\mathbb E}_T\exp[-\tfrac12\|D_A^{-1}(h-\mu_H)\|^2]},
\]
times an independent mean-one exponential for the excess. The conditional law and this comparison law have total variation distance \(o(1)\) whenever \(J/R\) has any finite limit.

For the covariance interpretation put \(f=\log I_0\), \(s=3/4\), \(z=v^{-s}\), and
\[
 V_x(v)=v^{-2s} f''(z),\qquad V_y(v)=v^{-2s} f'(z)/z .
\]
The vertical identity follows from integration by parts in the von Mises density, or from tangential differentiation of the rotationally invariant one-mode cumulant function. Define \(A_i=\int_0^\alpha V_i(v)\,dv\) and \(B_i=\int_\alpha^\infty V_i(v)\,dv\); both are positive when \(0<\alpha<\infty\). On the scale \(\sqrt R/T\), the conditional centered head sum is asymptotically Gaussian with variance \(A_i B_i/(A_i+B_i)\) in each constrained coordinate, diagonal in the radial case. This differs from the product tilt variance \(A_i\). The directional statement constrains only the horizontal coordinate.

## 2. Derivation by leaving a full tilted density in reserve

Under \(P_T\) the head and remainder are independent. When \(J/R\to\alpha<\infty\), the centered remainder, standardized by \(D_A\), has a density \(g_A\) converging uniformly to the standard Gaussian density in dimension one or two. Indeed the [sharp-tail local limit proof](mrb_haar_sharp_radial_directional_tail_prefactors_20261211.md) uses a block of order \(R\) whose angular tilt parameters stay in a fixed positive interval; retain instead the block \((\alpha+1)R\le j+1/2\le(\alpha+2)R\), completely outside the head for large \(r\). The standard deviations are still comparable to \(\sqrt R/T\) by the displayed variance integrals, and the same third-moment bounds apply. The pointwise characteristic limit, small-frequency Gaussian bound, compact annulus contraction and large-frequency power decay therefore give the same uniform local limit for the remainder. The head and remainder covariance limits follow from these Riemann sums: near zero the horizontal integrand is bounded and the vertical integrand is \(O(v^{-s})\). The third-moment bounds also give the weak Gaussian limit of the centered head sum on the scale \(\sqrt R/T\), including the degenerate case \(\alpha=0\).

For the radial event, use joint density of the head and \(S\) in original coordinates, then polar coordinates with \(q=|S|\) and rotate the head together with \(S\). Rotational invariance separates the direction, giving a factor \(2\pi q\,dq\) against the density evaluated at \((q,0)\). Untilting at the whole-sum point \((q,0)\) contributes \(e^{K(T)-Tq}\). Since \(q=r+u/T\) and the full tilted mean is \((r,0)\), the unnormalized likelihood relative to the comparison base \(P_T^{\rm head}\otimes e^{-u}\,du\) is, after discarding constants independent of the head and \(u\),
\[
 (1+u/(Tr))\,
 g_A\!\left(D_A^{-1}\big[(u/T,0)-(h-\mu_H)\big]\right).
\]
The calculation is valid for arbitrary bounded measurable tests of all head phases and the radial excess, by disintegrating over the continuous remainder density. For the directional event, use the scalar version with \(u/T\) instead of \((u/T,0)\) and no polar factor.

Uniform density convergence lets us replace \(g_A\) by its Gaussian limit. This Gaussian is globally Lipschitz, so replacing the \(u/T\) displacement by zero costs \(o(1)\) in \(L^1\) of the comparison base: \(T D_A\) grows like \(\sqrt R\). The polar factor differs from 1 by \(o(1)\) there and the densities are uniformly bounded. The limiting normalization is bounded away from zero, since \(D_A^{-1}(h-\mu_H)\) is tight under \(P_T\). Consequently normalizing yields the claimed total variation comparison.

If \(J=o(R)\), the horizontal head variance relative to the full variance is \(O(J/R)\). The vertical fraction is \(O((J/R)^{1-s})\), using its individual bound \(O(a_j/T)\). Thus the likelihood correction tends to 1 in \(L^1\). For positive fixed \(\alpha\), reweighting the weak, centered Gaussian head limit by the Gaussian likelihood produces the displayed variances via addition of precisions \(A_i^{-1}+B_i^{-1}\). In particular one can keep all early phases independent only below the critical \(r^4\) scale; at a fixed fraction of that scale the collective head fluctuation already detects the constraint imposed by the rest of the sum.
