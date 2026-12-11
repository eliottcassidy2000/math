# At deep prime powers, equal lifted color weights optimize the exact TV profile

December 11, 2026. Fix an odd prime \(p\ge5\) and any one signal strength \(\lambda>0\). In the full-unit Gaussian quotient modulo \(p^k\), restrict to the **lifted simplex of early-rate minimizers** classified in [the prime-power tie theorem](hadamard_collatz_full_unit_early_color_minimizers_20261211.md). For all sufficiently large \(k\), the **exact** total variation profile at that signal has a unique minimum at equal color weight. It has maxima exactly at the vertices of the lifted simplex. This holds for every prescribed finite signal strength, not just a small- or large-signal expansion. The depth threshold can depend on \(p,\lambda\); the theorem does not assert an optimizer outside the lifted family, or at every fixed small depth.

In particular this applies to the literal \(7^k\) clocks: the multiplier has full square-subgroup order already modulo 49 and the order lifts by the binomial valuation rule, while \(-1\) is not a square. The \(n\to\infty\) Gaussian profile limit is taken for each fixed quotient before \(k\to\infty\).

## 1. Independent quotient fibers and the exact variance curve

Let \(w\) be the sign-even base unit distribution modulo \(p\). Write \(r_w(j)=\widehat w(j)\) and define the Gaussian vector \(Y=(Y_0,\ldots,Y_{p-1})\) with covariance \(2\lambda r_w(i-j)\), mean zero. Its support is the zero-sum space. The one-fiber likelihood is
\[
       F_w(Y)=\frac1p\sum_{i=0}^{p-1}e^{Y_i-\lambda}.
\]
It has mean one. The factorization on the deeper quotient makes the total likelihood the average of \(m=p^{k-1}\) independent copies of \(F_w\). Put \(\sigma^2(w)=\operatorname{Var}(F_w)\). Direct Gaussian integration gives
\[
                   \sigma^2(w)=\frac1p\sum_j e^{2\lambda r_w(j)}-1.
\]
This is positive and strictly convex on the affine color space: the Fourier map is injective there and the exponential has strictly positive second derivative. At equal allocation it attains its unique minimum, by averaging multiplication by units. The vertices of the lifted simplex are a single orbit, so all have the same variance and no other point attains that maximum.

Elementary CLT heuristics would suggest these are the extrema of the absolute deviation of the \(m\)-fiber average. To get the *exact* extrema rather than only a limit against each fixed competitor, one needs convergence in derivatives as well.

## 2. A uniform twice-differentiable absolute-deviation CLT

All base weights in the lifted simplex are uniformly positive at fixed \(p\). Indeed its vertices have weights \((2/p)(1-\cos(2\pi ja/p))\) on the nonzero sign orbits, and the simplex is compact. Enlarge it slightly to a compact neighborhood in the affine color space where weights remain uniformly positive. There the covariance on the zero-sum space is uniformly positive definite. The Gaussian density and its parameter derivatives through order two are integrable, uniformly, even against any fixed power of \(F_w\): the observable is the **same function of the Gaussian coordinates** for each \(w\). Its notation indicates the varying law only.

For \(X_w=F_w-1\) write \(\phi_w(u)=\mathbb E e^{iu X_w}\). The joint mean-zero identity and the Gaussian density derivative bounds yield, uniformly and in \(C^2\) with respect to \(w\),
\[
           \phi_w(u)=1-\tfrac12\sigma^2(w)u^2+O(|u|^3).
\]
Also \(|\phi_w(u)|\le e^{-a u^2}\) near zero with a uniform \(a>0\). For any fixed small \(u_0>0\), there is a uniform \(\rho<1\) with \(|\phi_w(u)|\le\rho\) for \(|u|\ge u_0\). To see this, the law of \(F_w\) is absolutely continuous: condition on the transverse coordinates to a nonzero line in the zero-sum space. Along that line the sum of exponentials is strictly convex, has at most one critical point, and maps the continuous conditional Gaussian to an absolutely continuous law. Riemann–Lebesgue and continuity in total variation of the Gaussian parameters give uniform decay by a finite compact cover. The first two parameter derivatives of \(\phi_w\) are uniformly bounded for all \(u\) by the corresponding density derivative norms.

Let \(D_m(w)\) be the TV profile of the lifted quotient (or of \(m\) independent fibers). The elementary characteristic integral for absolute value yields
\[
 \sqrt m\,D_m(w)=\frac1\pi
       \int_0^\infty \frac{1-\Re[\phi_w(t/\sqrt m)^m]}{t^2}\,dt.
\]
For \(t\le u_0\sqrt m\), the small-\(u\) expansion and differentiation of the \(m\)-th power bound each derivative of the integrand through order two by \(C(1+t^2)e^{-a' t^2}\) for some \(a'>0\). The undifferentiated integrand is bounded near zero by the second moment and for \(t\ge1\) by \(2/t^2\). For \(t\ge u_0\sqrt m\), derivative integrals are at most a constant times \(m^2\rho^{m-2}\int_{u_0\sqrt m}^\infty t^{-2}dt\), hence tend to zero uniformly. Taking limits on bounded \(t\)-intervals using the displayed \(C^2\) expansion proves
\[
       \sqrt m\,D_m(w)\ \longrightarrow\ \sigma(w)/\sqrt{2\pi}
                              \quad\text{uniformly in }C^2.
\]
This use of the absolute-value transform avoids smoothing the kink at likelihood one.

## 3. Exact optimizers, not just liminf comparisons

At equal \(w\), the Hessian of \(\sigma\) on the affine tangent space is positive definite: the variance has positive-definite Hessian there, its gradient on the tangent space is zero, and \(\sigma>0\). It remains positive definite in a small ball. The \(C^2\) convergence gives the same strict convexity for \(\sqrt m D_m\) there for all large \(m\). Unit-multiplier symmetry forces its tangent gradient at the equal point to be zero for every \(m\); transitivity leaves only constant invariant gradients, which vanish under the sum-one constraint. Uniform convergence and the variance's strict gap outside the small ball force every global minimizer into that ball. Thus the exact minimum for large \(m\) is uniquely equal.

For maxima, the variance has a strict gap off neighborhoods of the vertices. At each vertex, the first derivative of \(\sigma\) in every direction toward another vertex is negative, by strict convexity of the variance and the equality of its endpoint values. There are finitely many such directions, so they stay uniformly negative in a sufficiently small neighborhood, and by \(C^1\) convergence the same holds for \(\sqrt m D_m\). A direction from that vertex into the simplex is a nonnegative combination of those edge directions. Integration along the segment shows that every other nearby point has smaller TV. The vertices are tied exactly by the unit action for every \(m\), completing the characterization.

The mechanism differs from the [pair correction at large signal](https://app.slack.com/archives/C0CR5PHT4LR/p1796958976090919): here the signal is fixed and arbitrary, and independence emerges by increasing the prime-power depth while preserving each marked fiber.
