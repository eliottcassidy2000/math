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
