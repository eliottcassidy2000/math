# A joint first-order recovery body for Mellin filter tests

**PROVED** for the positive local quadrature model; no actual Dirichlet zero cluster or unconditional prime sign is claimed. The [exact near-harmonic optimum](grh_positive_filter_exact_local_deformation_20261210.md) and [paired zero separation](grh_paired_exact_filters_common_zero_and_sharp_window_20261210.md) address width and common zeros. Here the additional observable is the entire vector of signal recovered by spending a small extra width, not merely a separate bound on each coordinate.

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

**Next test:** compute the inradius of \(B-B\) for concrete near-harmonic packets or determine how it degenerates when two Mellin test arguments coalesce.
