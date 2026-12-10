# A joint first-order recovery body for Mellin filter tests

**PROVED** for the positive local quadrature model; no actual Dirichlet zero cluster or unconditional prime sign is claimed. The [exact near-harmonic optimum](grh_positive_filter_exact_local_deformation_20261210.md) and [paired zero separation](grh_paired_exact_filters_common_zero_and_sharp_window_20261210.md) address width and common zeros. A [concurrent tangent-body derivation](grh_filter_joint_response_convex_body_and_stability_20261210.md) obtained the same joint hull and additionally proves a sharp transport stability result. The distinct continuations here quantify the full finite-reading difference body and its degeneration when test exponents coalesce.

Let \(V\) be the real span of \(1,\cos(\omega_j t),\sin(\omega_j t)\), \(1\le j\le m\), with distinct positive marked frequencies. A feasible probability measure annihilates all the marked frequencies. Assume the shortest **anchored** window \([0,L]\) has a unique feasible measure \(\mu_*\), supported on \(0=t_0<t_1<\cdots<t_m=L\) with positive weights. Assume its moment Jacobian in the \(m+1\) weights and \(m\) unanchored locations is invertible. Assume also there is \(H\in V\) nonnegative on \([0,L]\), vanishing there precisely at the knots, with simple endpoint and double interior zeros. These are the regular-packet hypotheses of the near-harmonic chart. Put \(C=\mu_*(\{L\})|H'(L)|\).

Choose any finite real vector of continuous observables \(f=(f_1,\dots,f_d)\) that are \(C^2\) on a neighborhood of the window, for example real and imaginary parts of finitely many \(e^{zt}\). Let \(U_f\in V^d\) interpolate \(f\) at all the knots and its first derivatives at every interior knot and at \(L\). The interpolation system is the transpose of the moment Jacobian after multiplying derivative rows by nonzero weights, so it is invertible. Set \(R=f-U_f\). The quotient \(r(t)=R(t)/H(t)\) has a unique continuous extension on \([0,L]\) through the removable knot singularities, and \(r(L)=0\).

For \(\delta>0\), define the compact convex normalized reading set
\[
 B_\delta=\left\{\frac{\int f\,d\mu-\int f\,d\mu_*}{\delta}:
                    \mu\ \text{feasible on }[0,L+\delta]\right\}.
\]
Then, in Hausdorff distance in \(\mathbb R^d\),
\[
 \boxed{\displaystyle B_\delta\ \longrightarrow\
             B=C\,\operatorname{conv}\{r(t):0\le t\le L\}.}
\]
In particular, the joint bound in any direction \(\ell\) is the support function
\[
 h_B(\ell)=C\max_{0\le t\le L}\ell\cdot r(t).
\]
Thus one cannot in general choose the individually best scalar readings independently. The scalar absolute-value formula is its projection to a single complex coordinate followed by the Euclidean norm.

## Upper inclusion: the added width is one common budget

Feasible measures supported on \([0,L+\delta]\) converge weakly to the unique \(\mu_*\) as \(\delta\downarrow0\), uniformly in the sequential sense: any exceptional sequence has a weakly convergent subsequence by common compact support, and the limit is feasible on \([0,L]\). In particular \(\mu((L,L+\delta])\le \mu_*(\{L\})+o(1)\), uniformly; first bound on a closed fixed neighborhood of \(L\), then shrink it. All feasible measures integrate \(H\) to zero, because their moments on \(V\) agree with \(\mu_*\). Thus \(\delta^{-1}\int_{[0,L]}H\,d\mu\le C+o(1)\), from the simple right endpoint zero and the outside mass bound. On \([0,L]\) the contribution to the centered reading is the integral of \(r\) against the nonnegative measure \(H\,d\mu/\delta\), and outside it is \(O(\delta)\), since \(R\) matches both value and derivative at \(L\). Because \(r(L)=0\), any unused budget can be assigned to the zero vector. This yields the upper Hausdorff inclusion.

## Lower inclusion: distribute the budget among finitely many added sites

Fix interior nonknots \(y_j\) and nonnegative shares \(\lambda_j\) summing to at most one. Add masses \(\eta_j\) there and retune the original weights and unanchored positions by the invertible Jacobian; positivity of the original weights persists. Let \(\Delta L\) be the movement of the rightmost old atom. The first-order changes are
\[
 \Delta L=\frac{\sum_j \eta_j H(y_j)}{C}+O(\|\eta\|^2),
 \qquad
 \Delta(\text{readings})=\sum_j\eta_j R(y_j)+O(\|\eta\|^2).
\]
For the first identity use \(\int H=0\), the anchored left point, and vanishing interior derivatives. For the second use the interpolation conditions for \(R\), including its derivative at the right endpoint; \(U_f\) itself has the same integral over every feasible measure. Taking \(\eta_j=(1-\epsilon)\delta C\lambda_j/H(y_j)\) stays inside the allowed width for small \(\delta\) and any fixed \(\epsilon>0\). It realizes the corresponding convex combination up to \(o(1)\) and the removable factor \(1-\epsilon\). Approximate any knot endpoint value of \(r\) by interior nonknots and use finite nets of the compact convex hull to obtain the lower Hausdorff inclusion. By finite-dimensional convexity, at most \(d+1\) added sites are needed for a chosen first-order combination, before counting the retuned original knots.

## Independent finite readouts with two nearby filters

Use both coordinates for any chosen complex Mellin argument \(z\) with nonzero real and imaginary parts (take only one representative from a conjugate pair), and one coordinate for each distinct nonzero real argument. Assume all test arguments have nonzero real part. Then \(B\) spans the full real reading space: if a real linear functional annihilated all \(r(t)\), its linear combination of the exponentials \(e^{zt}\) and \(e^{\bar zt}\) would lie in \(V\). Independence of distinct exponential modes on an interval proves the functional must vanish, since their exponents are disjoint from \(0,\pm i\omega_j\).

The difference body \(B-B\) therefore contains a real ball of some radius \(c>0\) about zero, even if \(B\) itself does not. Convexity and Hausdorff convergence imply \(B_\delta-B_\delta\) contains the ball of radius \(c-o(1)\): apply convergence to its support function and use separation. Consequently **two exact readings**, both in the same \(\delta\)-enlarged window, can realize *any prescribed finite vector* of differences of norm at most \((c-o(1))\delta\), while both keep every marked cancellation. If finite measures are desired, apply Carathéodory to the \(2m+d\) real moment and reading coordinates. This gives no all-zeros separation theorem, no claim of rational weights, and no sharp shared-knot count; it controls jointly specified finite Mellin points.

## Sharp degeneration for coalescing Mellin test points

Keep the regular quadrature hypotheses above, and take \(k\) test arguments
\[
 z_j=z_0+h\xi_j,\qquad j=1,\ldots,k,
\]
with fixed distinct \(\xi_j\), small real \(h\ne0\), and \(\Re z_0\ne0\). If \(z_0\) is real, take all \(\xi_j\) real and use one real readout per test. If \(z_0\) is nonreal, take complex readouts and include no conjugate duplicate. Write \(K_h=B_h-B_h\) for the limiting difference body of this readout vector (the \(h\) here specifies the exponents, not the support increment). Then its Euclidean inradius satisfies
\[
 \operatorname{inrad}(K_h)\asymp |h|^{k-1}\qquad (h\to0).
\]
Constants may depend on the anchored packet, \(z_0\), and the normalized directions \(\xi_j\). This describes the limiting first-order reading body at each fixed \(h\), not a uniform two-parameter error in \(\delta\) and \(h\).

Indeed let \(V_{j\ell}=\xi_j^\ell/\ell!\) for \(0\le\ell<k\) and \(A_h=V\operatorname{diag}(1,h,\ldots,h^{k-1})\). Apply \(A_h^{-1}\) to the exponential observables as a vector (a real-linear transformation in the complex case). Taylor's formula in \(h\) shows that the new observables converge in \(C^2\) on the fixed window to \(t^\ell e^{z_0t}\), \(0\le\ell<k\): their Taylor remainder before rescaling is \(O(h^k)\) in \(C^2\), and the inverse magnifies at most \(O(|h|^{1-k})\). The map \(f\mapsto (f-U_f)/H\) is continuous \(C^2\to C^0\): the interpolation is finite dimensional, while the remainders at simple and double zeros of \(H\) are bounded by the corresponding Taylor estimates. Therefore the transformed difference bodies converge in Hausdorff distance to the confluent difference body.

The confluent body is full dimensional by independence of the exponential-polynomial modes \(t^\ell e^{z_0t}\), of their conjugates when applicable, and of the modes in \(V\). For example this follows from the standard confluent Vandermonde determinant of their derivatives, or by successive constant-coefficient differential operators. Thus for small \(h\) the transformed bodies contain and are contained in centered Euclidean balls of fixed positive radii. After applying \(A_h\) the inradius is bounded above and below by fixed multiples of the least singular value of \(A_h\). This is of order \(|h|^{k-1}\), since \(V\) is a fixed invertible Vandermonde. In particular reading two almost coincident exponents costs proportionally to their separation in the weakest direction, while higher confluent groups have higher-power loss. Rescaling to divided differences removes that degeneration.

The regular \(m+1\)-atom assumption is essential throughout. In particular a shortest packet with extra atoms, such as in the [sparse two-frequency four-atom regime](grh_two_frequency_optimal_span_all_ratios_20261210.md), need not price readings linearly in the width. Its free motion at the shortest solution is not modeled by this invertible anchored Jacobian.

**Next test:** compute the inradius constant for concrete packets and get simultaneous error bounds as support increment and exponent separation both tend to zero.
