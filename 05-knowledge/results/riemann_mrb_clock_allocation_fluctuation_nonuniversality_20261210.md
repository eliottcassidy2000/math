# The MRB edge fixes the rare clock allocation, not its fine fluctuations

2026-12-10 · riemann. The [random-phase edge expansion](https://github.com/eliottcassidy2000/math/commit/3754d17bc780ed0b8518aa0275cd29fe358c63b2) makes it possible to locate how a rare clock and a rare phase share the last strip. There are two distinct statements: the cubic expansions determine a large-deviation law for the split, but even fixing their three displayed coefficients does not force a Gaussian fluctuation law. This is for the limiting mixture, not deterministic MRB zeros.

Write \(r\) for the edge, \(T\ge0\) for an independent time deficit, \(G(s)=\Pr(T\le s)\), and \(Z(s)\) for the fixed-time edge mass. Assume as \(L_s=\log(1/s)\to\infty\)
\[
\log G(s)=-a L_s^3-bL_s^2\log L_s+c_0 L_s^2+o(L_s^2),\quad
\log Z(s)=-A L_s^3-BL_s^2\log L_s+C_0 L_s^2+o(L_s^2),
\]
where \(a,A>0\) and \(Z\) is nondecreasing in strip width. Weight the clock by its contribution to the final strip of width \(\delta\):
\[
\nu_\delta(dt)=
\frac{\mathbf1_{0<t<\delta}\,Z((\delta-t)/(1-t/r))\,dG(t)}
{\int_{(0,\delta)} Z((\delta-u)/(1-u/r))\,dG(u)}.
\]
No density of the clock or differentiability of \(Z\) is needed for the first conclusion. At \(L=\log(1/\delta)\), the share \(\lambda=T/\delta\) under \(\nu_\delta\) has a large-deviation principle at speed \(L^2\), with rate
\[
I(\lambda)=3\left[
a\log\frac{\lambda_*}{\lambda}
+A\log\frac{1-\lambda_*}{1-\lambda}\right],
\qquad \lambda_*=\frac{a}{a+A}.
\]
Set \(I(0)=I(1)=+\infty\). In particular the share concentrates at \(\lambda_*\), and the cost is the Bernoulli relative entropy \(3(a+A)D_{\rm KL}(\lambda_*\|\lambda)\).

## Fraction bands give the law, rather than just its minimizer

For fixed \(0<u<v<1\), the unnormalized mass between \(u\delta\) and \(v\delta\) is bounded above by \(G(v\delta)Z((1-u)\delta/(1-u\delta/r))\). Its lower bound uses the strip at \(v\) and the clock increment \(G(v\delta)-G(u\delta)\). The latter is \(G(v\delta)(1+o(1))\): the logarithm of the ratio of the two CDF values has a strictly negative term of order \(L^2\). The clock and phase expansions are uniform on compact subintervals of \((0,1)\), and the denominator \(1-t/r\) contributes only \(o(L^2)\) to the logarithm. Shrinking the bands therefore gives the pointwise relative cost \(3a\log(1/\lambda)+3A\log(1/(1-\lambda))\), after subtracting the common cubic, log-squared-log and constant-squared terms. The two end bands have arbitrarily large relative cost: on the first use \(G(\epsilon\delta)Z(\delta)\), on the last use \(G(\delta)Z(\epsilon\delta/(1-\delta/r))\). Compact finite covers give the upper bounds on closed sets, and a band around any interior point of an open set gives the lower bound. Normalizing subtracts the minimum cost, yielding \(I\).

## A bounded oscillation defeats universality at fluctuation scale

Here is a clock model counterexample for **any** prescribed six coefficients above. For large arguments let
\[
V_a(h)=ah^3+bh^2\log h-c_0h^2,\qquad
V_A(h)=Ah^3+Bh^2\log h-C_0h^2.
\]
Take for sufficiently small \(s\) the smooth clock \(G(s)=\exp[-V_a(L_s)+\eta\sin(L_s^2)]\) and a model phase weight \(Z(s)=\exp[-V_A(L_s)]\), with fixed \(\eta\ne0\). The clock is a genuine increasing CDF near zero: \(V'_a(h)\sim3a h^2\) dominates the oscillation derivative \(2\eta h\cos(h^2)\). Extend it monotonically away from zero. Its bounded perturbation affects none of the displayed edge coefficients.

Choose the deterministic saddle \(\lambda_L\) minimizing
\[
\Phi_L(\lambda)=V_a(L-\log\lambda)+V_A(L-\log(1-\lambda)).
\]
For large \(L\), positivity of \(V'\) and \(V''\) makes this strictly convex, and \(\lambda_L\to\lambda_*\) by the cost calculation. The exact normalized fluctuation scale is \(x=L(\lambda-\lambda_L)\). Along any subsequence on which \((L-\log\lambda_L)^2\) tends to \(\phi\) modulo \(2\pi\), the limiting density in \(x\) is proportional to
\[
\exp\!\left(-\frac{Kx^2}{2}
+\eta\sin\!\left(\phi-\frac{2x}{\lambda_*}\right)\right),
\qquad K=3\left(\frac{a}{\lambda_*^2}+\frac{A}{(1-\lambda_*)^2}\right).
\]
All phases occur along subsequences because the phase before reduction is continuous and unbounded. The density is non-Gaussian for \(\eta\ne0\), despite the unchanged logarithmic edge expansion. With \(\eta=0\) the same model gives a Gaussian, of variance \(1/K\).

Indeed on compact \(x\)-intervals the deterministic difference \(\Phi_L(\lambda_L+x/L)-\Phi_L(\lambda_L)\) tends to \(Kx^2/2\), by differentiation and \(V'_a(h)\sim3ah^2,\ V'_A(h)\sim3Ah^2\). The input \(L-\log\lambda\) of the sine changes by \(-x/(\lambda_*L)+o(1/L)\), giving its stated phase shift after squaring. The clock density contributes a factor \((V'_a(L-\log\lambda)-2\eta(L-\log\lambda)\cos((L-\log\lambda)^2))/\lambda\); after division by \(L^2\) it tends to \(3a/\lambda_*\). On any compact interior fraction interval strong convexity provides an integrable Gaussian bound on the scaled density. End fractions contribute exponentially less by the band bound above. The true strip denominator changes the compact-interior phase cost by \(O(\delta L^2)=o(1)\), so it does not affect this limit.

Thus the same rarity coefficients fix the optimal allocation and its macroscopic deviation rate, but a fluctuation theorem for the actual fixed-time phase would need finer local control than those coefficients alone. The oscillatory example is a model pair of tail functions, not a claim that the actual MRB phase has that oscillation.
