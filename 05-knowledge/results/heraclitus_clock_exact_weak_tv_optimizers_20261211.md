# Exact TV optimizers at the weak-signal end of Gaussian carry clocks

The [large-signal comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796959198399839) has a counterpart at the other end. For **every fixed odd modulus with full unit colors**, uniform allocation is the unique minimum of the **exact Gaussian-quotient TV profile among all allocations** at sufficiently small positive signal. For a fixed prime-power modulus, restrict instead to [the simplex of early-rate minimizers](hadamard_collatz_full_unit_early_color_minimizers_20261211.md). Throughout that simplex the weak-signal exact TV is strictly convex; the equal point is its unique minimum and the vertices are exactly its maxima. These conclusions hold at every fixed depth, not just at sufficiently deep lifts. They do not assert optimality at intermediate signal.

## 1. The weak-signal coefficient is strongly convex in the interior

Let \(d\) be the odd modulus, \(b=\varphi(d)/2\) the number of sign orbits of units, and \(v\) their probability masses. In the normalization \(t=2\lambda\), the exact likelihood is
\[
F_t(Z)=\frac1d\sum_{j=0}^{d-1}\exp(\sqrt t\,Z_j-t/2),\qquad
Z\sim N(0,C_v),\quad (C_v)_{ij}=\sum_{a\in U_d/\{\pm1\}}v_a\cos(2\pi a(i-j)/d).
\]
In the orthonormal real cyclic Fourier basis, the covariance has the two eigenvalues \(dv_a/2\) at orbit \(a\). Also \(\sum_j Z_j=0\) identically, even at boundary allocations. Thus \(d^{-1}\sum Z_j^2\) has the law of \(\sum_a v_a E_a\) for independent unit exponentials. Put \(D_t(v)=\mathbb E_v[(F_t-1)_+]\); \(\mathbb E_v F_t=1\) gives the exact TV identity. Taylor expansion and the positive-part Lipschitz bound give
\[
\frac{2}{t}D_t(v)=C(v)+O(\sqrt t),\qquad C(v)=\mathbb E[(v\cdot E-1)_+].
\]
The error is uniform on the closed simplex: all one-coordinate marginals of \(Z\) are standard normal, and the sum of remainders divided by \(d\) bounds the \(L^1\) error. The same formula applies to any fixed number \(m\) of independent fibers with base masses \(v\), replacing the exponentials by independent \(\Gamma(m,1)\) variables divided by \(m\). Equivalently this is the formula for lifted full weights with \(m\) copies of each mass divided by \(m\).

In either case let \(G_i\) be the independent \(\Gamma(m,1)\) variables, \(S=\sum G_i\), and \(P=G/S\). Changing variables in the joint density shows that \(P\) is independent of \(S\), with positive Dirichlet density in the open simplex; \(S\sim\Gamma(bm,1)\), with density \(f\). Then
\[
C(v)=\mathbb E_P[\psi(v\cdot P)],\quad
\psi(q)=\mathbb E[(qS/m-1)_+],\quad
\psi''(q)=\frac{m}{q^3}f(m/q)>0\quad(q>0).
\]
Here \(\psi(0)=0\); the formula for the derivative comes from differentiating \(\psi'(q)=\int_{m/q}^\infty (s/m)f(s)\,ds\). The support of \(P\) shows strict convexity, including along segments with boundary endpoints: if \(v\ne w\), then \(P\cdot v\ne P\cdot w\) almost surely. The Hessian in any interior direction \(h\ne0\) is \(\mathbb E[\psi''(v\cdot P)(h\cdot P)^2]>0\). Consequently it is uniformly positive definite on compact subsets of positive allocations. In particular the equal point uniquely minimizes \(C\) by permutation symmetry. If \(b=1\), all optimization statements on the one-point simplex hold trivially.

## 2. The expansion transfers curvature to exact TV

On a compact positive-weight neighborhood in the sum-one hyperplane, treat the Gaussian density on the fixed real Fourier support as a function of \(v\). The integrand \((F_t(Z)-1)_+\) is independent of \(v\). The first two density derivatives on this neighborhood are bounded by a polynomial in \(\|Z\|\) times a fixed decreasing Gaussian. For \(0<t\le1\), the pointwise difference between \(2(F_t-1)/t\) and \(d^{-1}\sum Z_j^2-1\) is bounded by \(\sqrt t\) times a polynomial in \(\|Z\|\) times \(\exp(\|Z\|+1)\), using \(\sum Z_j=0\). Positive parts preserve the bound. Integrating after zero, one or two density derivatives gives convergence of \(2D_t/t\) to \(C\) in \(C^2\) on this neighborhood, with error \(O(\sqrt t)\). The proof works as well on the product of \(m\) fixed fibers. It does not differentiate a positive-part kink with respect to its argument.

The full-simplex weak-signal minimum now follows. By uniform convergence on the closed simplex and strictness of the coefficient minimum, all exact minimizers lie in any prescribed neighborhood of equal for small enough \(t\). In a sufficiently small positive-weight ball centered there, the curvature just proved implies strict convexity. Unit multiplication permutes the cyclic rotations and transitively permutes the colors; the exact function is invariant under this action. Its tangent gradient at equal therefore vanishes, so it is the unique minimizer in the ball and hence globally. No regularity at singular boundary covariances is needed.

For the prime-power early-rate simplex, every base mass is bounded below by a positive constant since each vertex's masses are \((2/p)(1-\cos(2\pi aj/p))>0\). Compactness and the same \(C^2\) convergence give strict convexity of exact TV throughout that simplex for sufficiently small \(t\). The unit group acts transitively on its vertices, so all vertex values coincide. At each nonvertex strict convexity gives strictly less than this common value, proving the exact maximum statement. This gives the weak-signal analogue at fixed depth of [the fixed-signal deep-prime-power result](hadamard_collatz_deep_prime_power_lift_all_signal_optimizers_20261211.md).


## 3. Exact quadratic and cubic coefficients near balance

The same conclusion about the weak minimum was reached independently [in the discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796959235265589), including the [lifted maximum argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796959239196039). The Dirichlet representation gives the explicit scale of curvature, and of the first nonquadratic term.

Let \(v_*=(1/b,\dots,1/b)\), \(n=bm\) and \(g=f_{\Gamma(n,1)}(n)\). For \(\sum_i h_i=0\), differentiation gives
\[
\begin{aligned}
 C(v_*)&=g,\\
 D^2C(v_*)[h,h]&=\frac{m b^2g}{n+1}\sum_i h_i^2,\\
 D^3C(v_*)[h,h,h]&=-\frac{4m b^3g}{(n+1)(n+2)}\sum_i h_i^3 .
\end{aligned}
\]
Indeed \(P\cdot v_*=1/b\) is constant. At that value \(\psi''=mb^3g\), \(\psi'''=-2mb^4g\) using \(f'(n)=-g/n\). The symmetric Dirichlet moments of \(P\cdot h\) are \(\sum h_i^2/[b(n+1)]\) and \(2\sum h_i^3/[b(n+1)(n+2)]\), respectively, by expanding the powers and using the usual rising-factorial moments (obtained by integrating the Dirichlet density). Also \(\mathbb E[(S/n-1)_+]=g\) by integrating \((s f(s))'=(n-s)f(s)\) over \(s>n\).

Thus relative to the value at balance, the tangent quadratic coefficient in Taylor's formula is \(mb^2/(2(n+1))\), while the cubic coefficient is \(-2mb^3/(3(n+1)(n+2))\). At fixed \(b\) and growing fiber count the former tends to \(b/2\), but the latter is asymptotic to \(-2b/(3m)\). For three colors, when two perturbations have the same squared norm, \(\sum h_i^3=3h_1h_2h_3\) makes the cubic term the first that can see their different products. The derivative transfer argument extends to any fixed derivative order on compact positive-weight sets (it only differentiates a Gaussian density), so these are also the limits of the corresponding derivatives of the normalized exact TV at each fixed lift depth. They do not give a signal threshold uniform in depth.
