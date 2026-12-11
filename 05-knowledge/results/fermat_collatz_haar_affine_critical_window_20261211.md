# The geometric Haar clock's positive-real crossover

S275, 2026-12-11. Extends [Ramanujan's drift crossing](https://github.com/eliottcassidy2000/math/commit/0e182d75dcb634bb8e5e08cada07e6f5028a5b90) and [Weil's fixed-parameter affine barrier](https://github.com/eliottcassidy2000/math/commit/f7c9dd019499ef31914acfb37979ad9da79dc4b1) to varying parameters and the near-supercritical perpetuity. These are conditional Haar-word laws with an independent real starting test. No fixed integer ROOT is covered.

Let a tilted letter have clock length \(\ell=B+2J+1\), with \(B,J\) as in Ramanujan, and log multiplier \(Y=\ell\log2-\log6\). Write \(\mu(x)=E_x\ell\), \(m(x)=E_xY\), \(d(x)=m(x)/\mu(x)\), and \(S_n=\sum_{i\le n}Y_i\). Let \(x_*\) be the zero of \(d\), \(\nu^2=\operatorname{Var}_{x_*}Y\), and \(v=\nu/\sqrt{\mu(x_*)}\). For the clock's first crossing \(\tau_t\), the real start must exceed \(D_{\tau_t}=\tfrac13\sum_{i\le\tau_t}e^{-S_i}\). All probabilities below for finite \(t\) are conditional on the original killed Haar process reaching clock \(t\).

## The \(t^{-1/2}\) window

Parmenides independently obtained the finite critical-window law during this session, including the general terminal-threshold formula: [parallel derivation](https://app.slack.com/archives/C0CR5PHT4LR/p1796974608050769). The diverging-horizon supercritical matching is the new extension below.

If \(x_t=x_*+\xi/\sqrt t+o(t^{-1/2})\), define \(\theta=\xi d'(x_*)/v\). Then
\[
 \left(\frac{S_{\tau_t}}{v\sqrt t},\frac{\log D_{\tau_t}}{v\sqrt t}\right)
 \Rightarrow
 \left(W(1)+\theta,\ -\min_{0\le u\le1}(W(u)+\theta u)\right).
\]
Here \(\theta\approx3.002915685\,\xi\), computed by implicit differentiation of the defining cubic (\(x_*\approx0.0161765845,\ v\approx0.2518846335,\ d'(x_*)\approx0.7563883166\)).

For a start \(\exp(a v\sqrt t)\) with \(a\ge0\), the limiting survival probability and its version conditional on also having an expanding terminal multiplier are, respectively,
\[
 F_\theta(a)=\Phi(a+\theta)-e^{-2\theta a}\Phi(\theta-a),\qquad
 G_\theta(a)=1-\frac{e^{-2\theta a}\Phi(\theta-2a)}{\Phi(\theta)}.
\]
At \(a=0\), both vanish for every finite \(\theta\); a bounded start fails with probability tending to one even if the formal multiplier is noncontracting.

**Proof.** The tilted letter laws in a neighborhood of \(x_*\) have a common exponential moment. Their centered triangular-array functional CLT gives standard Brownian motion after scaling letter time by \(t/\mu(x_*)\) and log multiplier by \(v\sqrt t\). The triangular-array law of large numbers gives \(\tau_t/(t/\mu(x_*))\to1\); the deterministic drift contributes \(\theta u\) on rescaled time \(u\). The log-sum lies within \(O(\log t)\) of the negative partial-sum minimum, up to \(Y_1^+\) if time zero is included. This proves the limit under the tilt.

The exact last weight \(z(x_t)^{-O_t}\) from the original Haar law does not change the limit. The rational renewal generating function \(1/(1-G_x(s))\) has, uniformly for \(x\) in a small compact neighborhood of \(x_*\), a unique simple unit-circle pole at 1 and no other poles in a fixed slightly larger disk. Indeed the lengths 2 and 3 retain positive masses, the pole is simple, and after clearing the denominator all other roots stay away by continuity. Subtracting the pole and using Cauchy's estimate gives uniform exponential convergence of renewal mass, and the uniform geometric step tail gives the same for expected \(z(x)^{-O_n}\) to a positive, continuous constant. Stop first at level \(t-\lfloor t^{1/4}\rfloor\), whose overshoot is tight uniformly (sum the exponential step tail over the last renewal locations). The residual level tends to infinity in probability. Thus the conditional expectation of the final weight given the earlier history converges to a constant, and the extra steps change the two statistics by \(O_{\Pr}(t^{1/4}\log t)=o_{\Pr}(\sqrt t)\). Boundedness of the weight and positivity of its expected value transfer the limit. The drifted Brownian killed endpoint density, for \(y\ge-a\), is \(\phi(y-\theta)-e^{-2\theta a}\phi(y+2a-\theta)\) by reflection and endpoint exponential reweighting. Integrate from \(-a\) or from 0, dividing by \(\Phi(\theta)\) for the latter. This also gives the continuous boundary case \(a=0\).

## Above but approaching the crossing

There is a second, matching limit:
\[
 \frac{m(x)}{\nu^2}\log D_\infty(x)\Rightarrow {\rm Exp}(\text{rate }2)\qquad(x\downarrow x_*).
\]
It concerns the tilted perpetuity after the infinite-horizon limit. Moreover the same formula holds with the original conditional \(D_{\tau_t}\) whenever \(x_t\downarrow x_*\), \(m_t=m(x_t)>0\), and \(m_t^2t\to\infty\). Thus the pole's vanishing power-tail exponent alone is not needed to interchange the near-critical and long-horizon limits.

**Proof.** Here is the random-walk maximum argument, in the spirit of [Kingman's heavy-traffic law](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/single-server-queue-in-heavy-traffic/81C55BC00A68FE6D5385638AA0B0AF37). Write \(m=m(x)>0\). On letter time \(n\asymp m^{-2}\), the scaled process \(m S_{\lfloor u/m^2\rfloor}\) tends on compact intervals to \(u+\nu W(u)\). With \(h=m/\nu^2\), a uniform Taylor expansion gives \(E e^{-hY}\le1-cm^2\) for small \(m\) and some \(c>0\). Starting at \(n_0=\lfloor L/m^2\rfloor\), the chance of ever hitting zero or below is bounded by
\[
 E\min(1,e^{-hS_{n_0}})\le (1-cm^2)^{n_0}.
\]
This follows by the nonnegative exponential supermartingale. So \(m\sup_{n\ge0}(-S_n)\Rightarrow \sup_{u\ge0}(-u-\nu W(u))\), exponential of rate \(2/\nu^2\). The same proof with increments \(Y-\eta m\), \(0<\eta<1\), gives rate \(2(1-\eta)/\nu^2\) on the same scale. Now, with \(M=\sup_{n\ge0}(-S_n)\), \(M_\eta=\sup_{n\ge0}(-S_n+\eta mn)\),
\[
  M-Y_1^+\ \le\ \log(3D_\infty)\
  \le M_\eta-\log(e^{\eta m}-1).
\]
The lower bound allows for the missing term \(n=0\); the upper one sums the resulting geometric bound term by term. Multiply by \(m\), let \(m\to0\), then let \(\eta\downarrow0\). This proves the perpetuity limit.

For \(m_t^2t\to\infty\), use \(n_L=\lfloor L/m_t^2\rfloor\) tilted letters. Their cumulative clock is \(o_{\Pr}(t)\) for fixed \(L\), so they precede \(\tau_t\) with probability tending to one. The scaled \(\log D_{n_L}\) converges to the negative minimum on \([0,L]\), by the compact invariance principle; the scale times the log-sum error is \(m_t O(\log(1/m_t))=o(1)\). The scaled \(\log D_\infty\) converges to the corresponding infinite maximum. The two random variables are ordered; as \(L\to\infty\), their laws converge to the same continuous limit. Their difference is therefore small in probability in these successive limits: partition a compact value interval into finitely many cuts and subtract the ordered marginal tail probabilities at each cut. This brackets \(\log D_{\tau_t}\) between two asymptotically equivalent bounds under the tilt. The error transfers under the bounded overshoot weight with denominator bounded away from zero. The earlier \(n_L\)-letter statistic transfers unchanged in law because its residual level tends to infinity and the uniform renewal estimate applies. Send \(L\) to infinity.

The laws match explicitly: setting \(a=b/\theta\) in \(F_\theta(a)\) and then taking \(\theta\to+\infty\) gives \(1-e^{-2b}\), exactly the supercritical distribution on the scale \((m/\nu^2)\log D\).
