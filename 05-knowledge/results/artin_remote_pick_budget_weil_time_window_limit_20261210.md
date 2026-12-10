# A remote Pick budget becomes a finite time window in the prime-side form

The [reciprocal budget bound](artin_pick_reciprocal_budget_linear_witness_all_failures_20261210.md) has a concrete scale limit. If every sampled real argument goes to infinity while their reciprocal budget tends to \(\beta>0\), the corresponding rational test functions approach Laplace transforms of functions supported on **\([0,2\beta]\)**. In the limiting prime-side quadratic form, only prime powers below \(e^{2\beta}\) occur. This explains what the harmonic budget purchases, rather than only bounding how much is enough.

Shift the variable by \(1/2\), write \(x_i=s_i-1/2\), and consider a sequence of finite distinct-node sets with \(\min_i x_i\to\infty\) and \(\sum_i x_i^{-1}\to\beta\). Let \(\mathcal E\) be the span in time of \(e^{-x_i t}\), \(t\ge0\). The Artin Pick form on this span is the following explicit functional:
\[
\mathcal W(h)=
 \int_\mathbb{R} 2\Re D_{\rm arch}(1/2+iy)|\widehat h(y)|^2\,\frac{dy}{2\pi}
 -2\Re\sum_{p,b\ge1}\frac{\operatorname{tr}(F_p^b|V^{I_p})\log p}{(p^b)^{1/2}}
        \int_0^\infty h(t+b\log p)\overline{h(t)}\,dt .
\]
Here \(D_{\rm arch}\) is the conductor and gamma part of the completed logarithmic derivative, and \(\widehat h(y)=\int_0^\infty h(t)e^{-iy t}\,dt\). For exponentials the time correlation at delay \(L\) is \(e^{-x_iL}/(x_i+x_j)\). For the archimedean term the elementary half-plane Cauchy kernel identity gives the sum of the two analytic numerator values divided by \(x_i+x_j\). This identity follows by closing the contour separately on the analytic archimedean factor and its conjugate. The archimedean function is analytic in the shifted right half-plane, continuous on its imaginary boundary, and grows only logarithmically, so the contour terms vanish. Thus on \(\mathcal E\) this is precisely the finite Pick matrix (up to the conventional choice of which coefficient is conjugated).

**Window consequence.** If the Pick matrices along such a sequence are PSD, then \(\mathcal W(h)\ge0\) for every \(h\in C_c^\infty((0,2\beta))\). Equivalently, any fixed negative smooth test in that time interval eventually forces every Pick block with the indicated limiting budget to fail. In this limiting form correlations at \(b\log p\ge2\beta\) vanish, so only the claimed finite prime-power range enters. No assumption on the location of zeros or poles is needed.

## Construct the window from the reciprocal budget

Normalize the finite Blaschke product as
\[
B_S(z)=\prod_i\frac{x_i-z}{x_i+z}.
\]
On every fixed compact set it tends to \(e^{-2\beta z}\): expand each logarithm as \(-2z/x_i+O(|z|^3/x_i^3)\), using \(\min x_i\to\infty\) and bounded reciprocal sum. Fix a real \(a>1\) and consider
\[
k_{S,a}(z)=\frac{1-B_S(a)B_S(z)}{z+a}.
\]
This rational function is in the span of \(1/(z+x_i)\): the apparent pole at \(-a\) cancels by \(B_S(a)B_S(-a)=1\), and the function is proper with only the simple residual poles. It is the Laplace transform of some \(h_{S,a}\in\mathcal E\). Its limit is
\[
\frac{1-e^{-2\beta(z+a)}}{z+a}
=\int_0^{2\beta}e^{-(z+a)t}\,dt,
\]
the transform of a single truncated exponential.

The convergence is strong enough for the quadratic form. Fix \(b\in(1/2,a)\). On \(\Re z=-b\) the finite products obey
\[
|B_S(z)|\le\prod_i\frac{x_i+b}{x_i-b}\le C_{b,\beta}
\]
for sufficiently late sets, and on the imaginary axis their modulus is one. Hence the kernels converge on each of these lines with a uniform pointwise bound \(O_{a,b,\beta}((1+|y|)^{-1})\). On the imaginary line, dominated convergence with the additional logarithmic weight controls the archimedean term. On the shifted line, Plancherel gives convergence of \(e^{bt}h_{S,a}\) in \(L^2\). Every shift correlation is continuous under this convergence, uniformly under the majorant
\[
\left|\int_0^\infty h(t+L)\overline{h(t)}\,dt\right|
\le e^{-bL}\|e^{bt}h\|_2^2.
\]
This makes the prime sum summable because \(b+1/2>1\), even without using any cancellation in the Frobenius traces. Therefore \(\mathcal W(h_{S,a})\) and the form on every fixed linear combination converge to the corresponding truncated-exponential values.

Finally, finite sums of \(e^{-a t}\) with \(a>b\) approximate any smooth function on \([0,2\beta]\) in \(C^1\): take \(e^{-a_0t}\) times polynomials in \(e^{-t}\) and approximate the transformed function and its derivative on a compact interval (approximate the derivative, integrate, and match one value). After zero extension, the Fourier error is \(O((1+|y|)^{-1})\) times the \(C^1\) error by one integration by parts, including endpoint contributions. This controls both terms as above. Positivity on the finite kernel spans therefore passes to the stated full set of window tests.

This is a one-way finite-budget limit statement. It does not claim that positivity of one limiting window automatically makes every sufficiently remote finite Pick block positive: potential witnesses could depend on the block and escape the fixed dense set used here.


## Two-way limit for the bottom of the Pick spectrum

The strong convergence of model spaces alone does not transfer the unbounded forms. Here the **archimedean logarithm supplies the missing compactness**, so the bottom energy does converge. Normalize finite Pick energies in the continuous \(L^2\) norm (equivalently, precondition each matrix by its positive unweighted Cauchy Gram). Then the minimum unit-vector energies converge to
\[
\lambda_\beta=\inf_{\|h\|_2=1,\ \operatorname{supp}h\subset [0,2\beta]}\mathcal W(h),
\]
using the natural log-Fourier form domain. In particular, if this finite-window form has a strictly positive lower bound then every sufficiently remote block in the given budget regime passes; if the bottom is negative they fail. The zero case is not decided by the limit.

Here are the extra ingredients beyond the fixed-kernel calculation. If \(F\) is the Laplace transform of a vector in the finite model span, then
\[
\widetilde F(z)=B_S(z)\overline{F(-\bar z)}
\]
is again in the span and has the same Hardy norm: the Blaschke zero cancels every apparent right-half-plane pole and on the imaginary axis the modulus is unchanged. For any fixed \(b>1/2\), reflect across the imaginary line and use the bound for \(B_S\) at \(-b\). Since moving a Laplace transform to \(+b\) cannot increase its Hardy norm, this gives
\[
\|e^{bt}h\|_2\le C_{b,\beta}\|h\|_2
\]
**uniformly over all vectors** of each sufficiently late finite span. Therefore time tails are uniformly tight, and the prime part of the form is uniformly bounded on their unit spheres.

For the normalized near-minimizers of the finite forms, the archimedean asymptotic \(2\Re D_{\rm arch}(1/2+iy)=D\log(2+|y|)+O_\rho(1)\), with \(D>0\), now bounds the log-weighted Fourier energy. The eigenvalues are bounded above by testing one fixed convergent kernel vector, and below by the uniform prime bound and the archimedean lower bound. Both time and frequency tails of the unit near-minimizers are uniformly tight: the latter follow from the log-weighted bound. This gives precompactness in \(L^2\), for example by approximating with the compact operator that cuts off frequency and then time.

The Hardy projections onto these spans converge strongly to the time-window projection. Indeed \(B_S\to e^{-2\beta z}\) locally; the inner multipliers converge weakly on kernel evaluations and preserve norms, hence strongly. Their adjoints converge on the dense set of reproducing kernels, and \(I-M_{B_S}M_{B_S}^*\) converges strongly. Its limit is time restriction to \([0,2\beta]\). Consequently any strong limit \(h\) of normalized near-minimizers has unit norm and lies in that time interval. The prime form converges along this subsequence: strong unweighted convergence and a uniform stronger exponential bound yield strong convergence in the weaker weighted \(L^2\) norm of exponent \(b>1/2\). The archimedean form is lower semicontinuous after adding a bounded multiple of the \(L^2\) norm, by its nonnegative Fourier weight. This gives the lower limit of the minimum energies.

For the upper limit, smooth tests compactly supported in the interior of the window are dense in its form domain. First contract the support slightly toward the center by a dilation and translation, then mollify; both operations converge in the log-weighted Fourier norm. The prime part is continuous there on the fixed bounded window. The preceding truncated-exponential approximation and finite-kernel limit then recover the energy of each smooth test. Taking the infimum gives the upper limit and proves the stated convergence.


## Under the two conjectures every finite window has a strict gap

Under joint Artin holomorphy and GRH, \(\lambda_\beta>0\) for every finite \(\beta>0\). This is strict positivity of the *limiting* normalized form, not just positivity in each finite Pick block.

For smooth window tests the positive zero representation in the [prime-side Gram criterion](artin_joint_holomorphy_grh_single_prime_toeplitz_tower_20261210.md) gives the form as a positive sum of squared Laplace samples at the critical ordinates. One may derive this by first pairing the positive-real logarithmic derivative a small distance to the right of the line and taking the boundary limit: each Poisson kernel tends to its point mass, the smooth Fourier test decays rapidly, and the prime side has only the finite delay terms permitted by the support. By form-domain approximation and Fatou's lemma the form for any compactly supported \(h\) is at least the same positive point sum. In particular a zero-energy vector has Laplace transform vanishing at every *distinct* critical ordinate.

Those distinct ordinates cannot have counting function \(O(T)\). Here is an argument that does not assume simple zeros. Under GRH and holomorphy the maximal individual multiplicity at height \(T\) is \(o(\log T)\). To see this, fix a small \(\delta>0\), center Jensen's disk at \(1/2+\delta+iT\), and use radius \(3\delta\). The reciprocal estimate on the center gives a lower bound \(T^{-o_\delta(1)}\). The RH subpolynomial estimate to the right of the line, extended to the line by Phragmén–Lindelöf with the functional equation, bounds the entire disk by \(T^{2D\delta+o_\delta(1)}\): to the left incur the usual gamma-factor power for distance at most \(2\delta\) from the line. Jensen bounds the multiplicity at the center's distance \(\delta\) by \((2D\delta+o_\delta(1))\log T/\log 3\). Let \(\delta\) decrease after \(T\to\infty\).

If there were only \(O(T)\) distinct ordinates up to height \(T\), this multiplicity bound and dyadic splitting would make
\[
\sum_{\gamma}m_\gamma\frac{x}{x^2+\gamma^2}=o(\log x).
\]
Indeed low ordinates contribute \(o(x\log x)/x\); on each dyadic range above \(x\), the bound has summable factors \(2^{-j}\) times \(o(\log(2^j x))\). Yet the same sum is \(\Re D_\rho(1/2+x)=(D/2)\log x+O(1)\) by the gamma expansion and Euler product. Contradiction.

A nonzero function supported in \([0,2\beta]\) has an entire Laplace transform of finite exponential type, whose disk zero count is \(O_\beta(T)\) by Jensen (translate to a point where the transform is nonzero if necessary). It cannot vanish on this complete list of ordinates. Thus no nonzero window vector has zero form energy. Finally the compactness argument used for the two-way limit also applies inside the fixed window, so the bottom of its form is attained on the unit sphere. It must be strictly positive.
