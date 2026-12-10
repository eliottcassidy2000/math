# Exact positive span for the first and fourth harmonics

**PROVED** as a Fourier moment result; any application to a GRH prime sign is **CONDITIONAL**. The [consecutive-harmonic optimum](grh_positive_filter_consecutive_harmonics_sharp_span_20261210.md) packs the first \(m\) frequencies into a regular positive packet. The sparse pair \(\{\gamma,4\gamma\}\) is different: its uniquely optimal packet has four unequally spaced atoms, even though it cancels only two frequencies. This is outside the consecutive-harmonic perturbation regime.

Let \(y=7-2\sqrt{10}\), and put
\[
 b=(3-y)^{-1/2},\qquad
 s=b(1-\sqrt{1-y}),\qquad
 a=\arccos(-s),\qquad \beta=\arccos b.
\]
Among probability measures with \(\widehat\mu(\gamma)=\widehat\mu(4\gamma)=0\), the shortest possible supporting interval has length \(2a/\gamma\), about \(3.7138292065/\gamma\). Up to translation the unique measure places total mass \(b/(b+s)\) equally on the endpoints \(\pm a/\gamma\) and total mass \(s/(b+s)\) equally on the two interior points \(\pm\beta/\gamma\). Separate two-point filters cost \(5\pi/(4\gamma)\), about \(3.9269908170/\gamma\).

## Quartic dual and uniqueness

Center the interval and scale \(\gamma=1\). The definitions give \(0<s<b<1/\sqrt2\),
\[
 s^2-2bs+3b^2=1,\qquad s b^2(2b-s)=1/8.
\]
For the second identity use \(y/(3-y)^2=1/8\); for the first use \((s/b)^2-2s/b=-y\). It follows that for some real \(\alpha\),
\[
 (x+s)(x-b)^2(x+2b-s)=x^4-x^2+\alpha x+\tfrac18
                    =\tfrac18 T_4(x)+\alpha x,
\]
where \(T_4(\cos u)=\cos(4u)\). On \([-s,1]\) the product is nonnegative and vanishes exactly at \(-s\) and \(b\). Every measure centered in \([-a,a]\) that annihilates frequencies 1 and 4 integrates this expression at \(x=\cos u\) to zero. Its support is therefore contained in \(\{-a,-\beta,\beta,a\}\). A strictly shorter centered interval loses the endpoints, and the remaining points have positive \(\cos u\) so cannot annihilate frequency 1. At length \(2a\), the masses at the two absolute radii are determined by their total and the zero cosine moment at frequency 1; vanishing of the dual then gives the cosine moment at 4 automatically.

The sine moments determine the two mass differences within the signed pairs. Their \(2\times2\) matrix is invertible because the ratios \(\sin(4u)/\sin u=4\cos u(2\cos^2 u-1)\) at \(a\) and \(\beta\) have opposite signs, by \(0<s<b<1/\sqrt2\). Thus the mass differences both vanish, proving uniqueness, not just uniqueness in the symmetric subclass.

## Exact retuning for a sparse detuning

For all real \(\lambda\) sufficiently close to 4, the unique optimum for frequencies \(1,\lambda\) still has four atoms and varies analytically. To see this, let
\[
 D(u)=\cos(\lambda u)+\kappa\cos u
\]
and solve \(D(\beta)=D'(\beta)=D(a)=0\) for \(\kappa,\beta,a\) near the above solution \(\kappa=8\alpha\). The Jacobian determinant is, up to sign, \(\cos\beta\,D''(\beta)D'(a)\), nonzero: the interior roots of the quartic certificate were exactly double and the outer roots simple. The implicit function theorem applies. For the nearby parameters the certificate stays nonnegative on \([-a,a]\), with only these four roots. This follows by continuity away from their neighborhoods, by the positive second derivative at the interior double roots, and by the signed nonzero derivative at the endpoints. The endpoint cosine remains negative and the interior cosine positive, so the same mass formula with \(s=-\cos a\), \(b=\cos\beta\) gives a positive probability measure. Vanishing of \(D\) at its atoms supplies the second cosine equation, and symmetry supplies the sine equations. The earlier strict lower bound argument and the invertible sine matrix persist, proving the exact optimum.

For normalized first frequency, the derivative of optimal width is \(2a'\), where
\[
 \kappa'=\frac{\beta\sin(\lambda\beta)}{\cos\beta},\qquad
 a'=\frac{a\sin(\lambda a)-\kappa'\cos a}{-\lambda\sin(\lambda a)-\kappa\sin a}.
\]
At \(\lambda=4\) this is \(2a'\approx-0.6295754094\). Unlike a centered perturbation of a consecutive packet, changing the ratio alone gives a first-order width change.

## Rational filters: a two-test way to avoid off-line erasure

Unlike the geometric packet, this optimal real-knot packet has not been shown to have only critical-line Mellin zeros after rationalization. There is nevertheless a direct option for the [quadratic compact sign criterion](quadratic_grh_rational_geometric_filters_window_bound_20261210.md). Translate the supporting interval to start at zero, approximate its dilation knots by rational squares \(d_j\ge1\) and its masses by positive rationals \(w_j\) summing to one, and form
\[
 P(z)=\sum_j w_j d_j^{\,3/2-z}.
\]
The critical-line response approximates the four-atom Fourier response with arbitrary accuracy at finitely many reported ordinates, with arbitrarily small increase in log-span. For example, changing each log-knot by at most \(\eta\) and the masses by total absolute error \(\delta\) incurs error at most \(|\omega|\eta+\delta\) at frequency \(\omega\). Rational squares ensure the coefficients of the dilation operator are rational.

Use **two** gates, with factors \(P\) and \(P_\epsilon=(P+\epsilon)/(1+\epsilon)\) for rational \(\epsilon>0\). They are positive on the real Mellin axis, normalized to \(1\) at \(3/2\), contractive on that line, and have no common root anywhere. The second changes the suppression budget by at most \(2\epsilon\) and adds no log-span. For an off-line nonreal singularity that survives the movable \(c\)-factor and any common geometric factors, at least one gate retains it; demanding *both* eventual nonpositive signs suffices for the original Landau converse. For a real exceptional zero, both factors are positive and the same movable \(c\)-factor reverses the sign as before. In the forward direction these small errors must be paid in the absolute zero budget along with the remaining ordinates. This is a construction for certified pairs of frequencies, not evidence of such a relation for actual zeros.

**Next test:** determine the extremal span for \(\{\gamma,2m\gamma\}\) beyond \(m=2\), and distinguish sparse packets that admit a single non-erasing rational realization from those requiring paired signs.
