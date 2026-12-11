# Detuning a three-height Dirichlet bank strictly raises its cutoff

2026-12-11. Continue [Ramanujan's resonant elliptic cutoff](grh_arithmetic_progression_three_height_elliptic_cutoff_20261211.md) and [Hadamard's full-torus cutoff](hadamard_dirichlet_multiheight_random_walk_cutoff_20261211.md). Use heights \(0,h,2h+d\) with \(h\to\infty\) in their prime-equidistribution range and a fixed real detuning \(d\). Under the same fixed-bank conductor slack, the exact cutoff between infinite and finite large-deviation cost for the three modulus targets is \(A(d)=4/C(d)^2\), where the following one-dimensional smoothing has an exact pure saddle:
\[
\begin{split}
 g_x(\alpha)&=\mathbb E_t|x+(1-x)e^{i\alpha}\cos t|,\qquad 0\le x\le1,\\
 K_d(\alpha,x)&=\int_0^\infty e^{-s} g_x(\alpha-ds)\,ds,\\
 C(d)&=\max_\alpha\min_xK_d(\alpha,x)
      =\min_x\max_\alpha K_d(\alpha,x).
\end{split}
\]
The angular functions have period \(\pi\). The cutoff is even and **strictly increasing in \(|d|\)**, from the elliptic value \(12.96508916\ldots\) at exact resonance to the independent-relative-angle value \(14.5199\ldots\) in the sequential large-detuning limit. Thus every finite nonzero detuning lies strictly between these cutoffs, not in either endpoint class. Only the stated prime polynomial is involved, not GRH.

## Which phase is slow?

After removing the middle carrier and the fixed phases at \(X\), let \(y=p/X\). The outer contributions are \(e^{i(d/2)\log y} e^{\pm i(h+d/2)\log y}\) after adjusting the fixed angular origin. On any \(y\)-interval away from zero, the fast angle averages uniformly exactly as in the resonant proof. The *common* outer phase retains the slow drift \((d/2)\log y=-ds\) with \(s=-\log y/2\). The capacity integral has radial weight \(dy/(2\sqrt y)=e^{-s}ds\) after reversing endpoints. This is a wrapped exponential smoothing of the angular geometry, not a second uniform angle at fixed \(d\).

For an alignment \(\alpha\), optimize over nonnegative support weights with total one. Reflection of the fast angle exchanges the outer weights and fixes the center, so convexity allows minimum at equal outer weights; the capacity for the equal target is \(\sqrt A\min_x K_d(\alpha,x)/2\). To justify the cutoff for characters, the same fast-angle averaging applies to the Bessel cumulant at every fixed deterministic weight, now retaining \(d\log y/2\). Below cutoff an angular net and the deterministic support bound exclude the event. At equality the large-tilt log Bessel loss forces infinite rate, uniformly in the net: the angular multiplier at any unit-total nonnegative weights has second moment at least \(1/3\) and is bounded by 1, so it stays bounded below on a set of uniformly positive measure. Above cutoff take an alignment with positive support slack and apply the positive-cone Legendre tilt at a slightly higher target. If a saddle weight vanishes, its projected tilted mean is at least the higher target by the complementary-slackness inequality. Signed perturbations of that weight are legitimate fixed overlay measurements for the scalar moment transfer. The same supporting-line argument as in the [asymmetric transfer](kaczynski_dirichlet_unequal_targets_boundary_constant_and_transfer_20261211.md) concentrates the three projected values at their tilted means. This proves finite rate with no additional conductor budget. With a compact angular net and optimization over alignment the argument also gives the infimum of the fixed-alignment rates, though that rate is not evaluated here.

## The saddle and strict monotonicity

By pairing \(t\) and \(t+\pi\) in the square-root formula, \(g_x\) for \(0<x<1\) is symmetric about quadrature, strictly increasing towards quadrature on one half-period and strictly decreasing on the other. Fix \(d>0\). It satisfies the scalar resolvent equation \(d\,\partial_\alpha K_d=g_x-K_d\). At the peak of \(g_x\) the right side is strictly positive, and at its trough strictly negative. On the descending half, \(e^{\alpha/d}(g_x-K_d)\) is strictly decreasing because its derivative has the sign of \(g_x'\) (or use the same assertion integrated over that half). It has exactly one zero there, the unique maximizer of \(K_d(\cdot,x)\). The ascending half gives the unique minimum.

For each phase \(K_d(\alpha,\cdot)\) is strictly convex for \(d>0\), since on a positive-measure set the two complex vectors in the norm are noncollinear. The function \(M_d(x)=\max_\alpha K_d(\alpha,x)\) is strictly convex as well: evaluate at an intermediate maximizer to obtain the strict Jensen inequality. Its minimum is interior. At \(x=0\), the first variation is \(-\mathbb E|\cos t|\), independent of phase (the interference term integrates to zero), and at \(x=1\) it is \(+1\). These one-sided derivatives are uniform in phase by dominated difference quotients, discarding an arbitrarily short neighborhood of \(\cos t=0\) first. At the interior minimum \(x_d\), uniqueness of its maximizing phase \(\alpha_d\) gives the envelope derivative \(M'_d(x_d)=\partial_xK_d(\alpha_d,x_d)=0\). Thus \(x_d\) is also the minimum at that fixed phase. This proves the pure saddle; at \(d=0\) it follows directly from quadrature dominance.

Let \(T_d\) denote the angular smoothing on functions. For \(0<d_1<d_2\), the exponential resolvent identity is
\[
 T_{d_2}=\tfrac{d_1}{d_2}T_{d_1}+
            (1-\tfrac{d_1}{d_2}) T_{d_2}T_{d_1}.
\]
It follows on each Fourier mode from the multiplier \((1+2ind)^{-1}\), hence on continuous functions. Smoothing a nonconstant periodic function by \(T_{d_2}\) lowers its maximum strictly, since the angular kernel has full support. Consequently \(M_{d_2}(x)<M_{d_1}(x)\) at every interior \(x\). Apply this at \(x_{d_1}\) to prove strict decrease of \(C(d)\). For \(d_1=0\) the same strict comparison with the maximum of \(g_x\) works. Evenness is angle reflection. As \(d\to\infty\), the uniform limit is the angular mean \(\overline g_x\), whose minimizer is the symmetric three-walk optimum (all weights equal by full exchangeability). This identifies the two limiting values and the strict interpolation.

## Explicit approach at both ends

Let \(x_0\) be the elliptic minimizing middle share and \(C_0=C(0)\). For \(d\to0\),
\[
 C(d)=C_0+\tfrac12g_{x_0}''(\pi/2)d^2+O(d^4),\qquad
 g_x''(\pi/2)=-x^2(1-x)^2\mathbb E_t
 \frac{\cos^2 t}{[x^2+(1-x)^2\cos^2 t]^{3/2}}.
\]
Indeed, near the unique quadrature phase and interior weight, \(g_x\) is smooth and even about \(\pi/2\), with strictly negative curvature there. Moving the phase by \(d\) cancels the mean radial delay; its variance leaves \(d^2\) in the quadratic term. More explicitly, putting \(\alpha=\pi/2+u\), the second-order cost is proportional to \((u-d)^2+d^2\). Exponential tails allow the local Taylor expansion with \(O((|u|+|d|)^4)\) remainder. Using the test weight \(x_0\) localizes any maximizing \(u=O(d)\); using the test phase \(u=d\) and minimizing perturbs \(x_0\) only by \(O(d^2)\), since \(g_x(\pi/2)\) has positive \(x\)-curvature there. These give the matching estimates. Hence the cutoff rises initially by the positive coefficient \(-A(0)g_{x_0}''(\pi/2)/C_0\) times \(d^2\).

For \(d\to+\infty\), let \(F_x\) be the mean-zero periodic primitive of \(g_x-\overline g_x\); write \(x_\infty=1/3\). Integrating by parts gives \(K_d=\overline g_x+d^{-1}(F_x-T_dF_x)\). A second primitive shows the last term involving \(T_dF_x\) is \(O(d^{-2})\), uniformly. The angular functions are uniformly Lipschitz in \(x\), and the mean is strongly convex in a neighborhood of \(1/3\) by restricting its norm integrand to a noncollinear compact patch. The optimizing weight therefore differs in value from simply using \(1/3\) by \(O(d^{-2})\) in the first-order minimization. Thus
\[
 C(d)=C(\infty)+\frac{\max_\alpha F_{1/3}(\alpha)}d+O(d^{-2}).
\]
The primitive is nonconstant of mean zero, so the coefficient is strictly positive. This gives an explicit \(1/d\) approach to the full-torus cutoff from below; it is a sequential detuning result and does not claim a simultaneous growing-detuning error for the actual prime sums.
