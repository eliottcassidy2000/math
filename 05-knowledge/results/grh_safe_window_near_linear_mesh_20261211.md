# The two-term GRH-optimal safe windows need only a near-linear grid

**Proved.** Put \(\lambda=\log(1/L)\) for log width \(L\), with \(e^L>1\) algebraic. The safe algebraic four-box construction attains the optimized two-term absolute zero budget with only
\[
                             P=\lceil\lambda\log(2+\lambda)\rceil
\]
grid intervals, instead of the high polynomial mesh in the [first adaptive construction](grh_adaptive_signed_uniform_two_term_budget_20261210.md). For a fixed weighted Dirichlet family, the gap from the continuum two-term expression is \(O_{\mathcal F}(1/\log(2+\lambda))\) for these windows. The gain is a size estimate for a window constructor, not a bound on coefficient bit length or a GRH proof.

## 1. Sample the optimizer directly; keep its exact Fourier aliases

Let \(F_*\) be the Fourier transform of the real centered unit-width minimizer. Use the [forced tail estimate](grh_log_moment_finite_certificates_20261211.md):
\[
                       \int_R^\infty y|F_*(y)|\,dy\ll 1/R .
\]
Set \(h=1/P\) and shrink the density's support by factor \(1-6h\), for \(h<1/12\); denote its transform by \(F(y)=F_*((1-6h)y)\). Its cost differs from \(J_*\) by \(O(h)\), its log moment differs from \(H_*\) by \(O(h)\) by the same dilation, and the tail bound is uniform. In particular its logarithmic tail is \(O((1+\log R)/R)\).

There is also a pointwise bound \(F(y)=O((1+|y|)^{-2})\), uniformly in \(h\). Reproduce \(F=F*\psi\) using a fixed Schwartz kernel whose multiplier is identically 1 on the physical support. For \(|u|\ge |y|/2\), the unweighted tail of \(|F(u)|\) is \(O(|y|^{-2})\) by the weighted bound, and \(\psi\) is bounded. For \(|u|<|y|/2\), bound the kernel by rapid decay and use the common \(L^1\) norm. This argument fixes the pointwise accuracy needed at the aliases of zero.

Write \(Q=2\pi/h\) and \(I=[-Q/2,Q/2]\). The periodized transform
\[
                      A(u)=\sum_{k\in\mathbf Z} F(u+kQ)
\]
converges uniformly on \(I\). Its Fourier coefficients are \(h\,g(jh)\), with the sign convention \(A(u)=\sum_j h\,g(jh)e^{-ijhu}\) and \(g\) the shrunken density: integrate over a period, unfold the sum, and apply Fourier inversion. Only finitely many coefficients are nonzero by the physical support. Also \(A(0)=1+O(h^2)\), since all nonzero aliases there are \(O(h^2/k^2)\). This is the mass sidecar that would be lost by just estimating averaged alias energy.

With \(w_m(y)=|y|(\log(2+|y|))^m\) for \(m=0,1\),
\[
                  \int_I w_m(u)|A(u)-F(u)|\,du
                           =O(h(\log(2/h))^m).
\]
Indeed \(w_m(u)\le w_m(u+kQ)\) for \(u\in I\), and the shifted intervals partition the outside frequencies for \(k\ne0\). No stronger \(C^r\) smoothness of the original optimizer is used.

## 2. The four boxes kill alias zones at the same order as the principal error

Use the ordinary width-\(h\) four-box multiplier in normalized coordinates, \(B(y)=\operatorname{sinc}^4(hy/2)\) in modulus. In the principal interval, \(1-B(y)\ll\min(h^2y^2,1)\); integrating against \(w_m(y)|F(y)|\) costs \(O(h(\log(2/h))^m)\) by the tail estimate, either by partial summation or dyadic bands. Together with the preceding alias bound this controls the principal interval for \(AB\).

Outside it, put \(y=u+kQ\) with \(u\in I,\ k\ne0\). The sine numerator is the same up to sign, and the denominator is \(\gg |k|\). Thus
\[
  \sum_{k\ne0} w_m(u+kQ)\,|B(u+kQ)|
                     \ll h^3|u|^4(\log(2/h))^m
\]
using \(\sum_{k\ge1} k^{-3}(1+\log k)<\infty\). Integrating \(|F(u)|\) against \(h^3|u|^4\) on \(I\) costs \(O(h)\): the truncated third moment of \(d\nu(u)=|u||F(u)|du\) is \(O(Q^2)\) from the inverse-linear tail. Integrating \(|A-F|\) there also costs \(O(h)\), since \(h^3|u|^4\ll |u|\) on \(I\). The original tail outside \(I\) has the same weighted bounds. This yields an \(O(h)\) leading-budget error and \(O(h\log(2/h))\) logarithmic error. Near zero, where \(y\log y\) has the opposite sign, pointwise alias control is \(O(h^2)\) and the multiplier error is \(O(h^2y^2)\), so this piece causes no larger error.

Round each of the \(O(1/h)\) coefficients of \(A\) to a rational within \(h^5\), then normalize them to sum one. Before normalization the \(O(h^4)\) uniform transform error costs \(O(h^2(\log(2/h))^m)\) after multiplication by \(B\), by scaling its integrable weighted norm. Normalization costs \(O(h^2)\) times the bounded new norm because the original mass was \(1+O(h^2)\). The total occupied interval after the four boxes remains width at most one, by the initial shrink.

## 3. Transport to genuinely safe algebraic windows

Apply [root reflection](grh_algebraic_profile_transport_root_reflection_20261210.md) to the rational grid polynomial before placing the boxes. It preserves the exact periodic modulus, **including the aliases**. Replace the four ordinary boxes by the distinct positive fixed exponential tilts of physical width \(L/P\) as in [the safe two-term construction](grh_adaptive_signed_uniform_two_term_budget_20261210.md). Their rational-grid base is \((e^L)^{1/P}\), algebraic, and the root location condition for detection is the same. The box perturbation estimates from that construction cost \(O(LP)\) in \(J\) and \(O(LP\log(2P))\) in the positive-log norm. The reflected grid modulus is bounded by the original coefficient variation, uniformly bounded here by the bounded density and total rounding error. In particular the perturbation estimate does not depend on the variation after root reflection.

Partial summation of the ordinates and the bounded unweighting tilt then give the two-term expression with the errors generated by \(\lambda/P+\log(2P)/P\), the exponentially small box tilt cost, and the sampling error. For the displayed \(P\) these total \(O_{\mathcal F}(1/\log(2+\lambda))\). This proves a sufficient **near-linear grid size**. It does not show that a linear grid cannot do the same by more careful correction. The decisive next test at \(P\asymp\lambda\) is whether signed quadrature can cancel the \(O(1/P)\) leading alias cost while keeping the algebraic detection strip.
