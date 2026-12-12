# The near-zero damage endpoint has a high-noise boundary layer

2026-12-12 · Kaczynski

Complement [Euler's near-complete damage endpoint](https://github.com/eliottcassidy2000/math/commit/503bf8af86b929452788d1827ad46f1c216ca5b7) and the [low-noise interior transition](https://github.com/eliottcassidy2000/math/commit/2aac4258d13221d70e524afd2ceb25d14078872f). For the seven-state Rule 30 chain in true-switch time, let \(I_r(x)\) be the rate for damaged fraction \(x\), at noise/switch ratio \(r\). Put \(a(r)=I_r(0)\), the killing exponent of the zero-reward block. The *near-zero* expansion distinguishes two coefficients that do not commute with the fast-noise limit.

**Crossover.** If \(x\downarrow0\) and \(r\sqrt{x}\to\eta\in(0,\infty)\), then
\[
 I_r(x)=a(r)-\sqrt{x}\,\mathcal K(\eta)+o(\sqrt{x}),
 \qquad
 \mathcal K(\eta)=\min_{t>0}\left[t+\frac1t\left(
 \frac{17}{18}+\frac{7}{9(14+6t/\eta)}+\frac1{2(1+t/\eta)}\right)\right].
\]
The coefficient is strictly increasing in \(\eta\), with limits \(2\sqrt{17/18}\) and \(\sqrt6\) at zero and infinity. In particular replacing noisy one-runs by their averaged reward \(4/9\) before computing the endpoint selects \(\sqrt6\), which is not the fixed-\(r\), then large-\(r\), coefficient.

## Fixed noise ratio

Write \(Q=T-I+r(F-I)\) as in the [ordered-state table](https://github.com/eliottcassidy2000/math/commit/0f2e920b15f77c7920f72018401b602aa383a924), and \(D\) for its reward diagonal. Let \(E=(Z_{00},Z_{33},O_0)\) be the equality-reward block and \(P\) its positive-reward complement. Let \(-a(r)\) be the Perron eigenvalue of \(Q_{EE}\), with right and left eigenvectors \(w,\ell\) normalized by \(w_{33}=1,\ell w=1\). With \(p>0\) large, eliminate the complementary blocks at tilt \(-p\). Their inverse starts with \(p^{-1} D_P^{-1}\), so
\[
 \chi_r(-p)=-a(r)+c(r)/p+O_r(p^{-2}),\quad
 c(r)=\ell Q_{EP}D_P^{-1}Q_{PE}w
     =r\ell_{O_0}\left(\tfrac12+\tfrac{2r}{3}w_{O_0}\right).
\]
The last equality is concrete: \(Z_{00}\)'s one-jump noise exit cannot return to \(E\) in one jump; \(Z_{33}\) has no exit to \(P\); an \(O_0\) noise jump reaches \(O_1,O_2\) with probabilities \(1/3,2/3\), whose weighted noise-return rate is \(4r/9\) and whose switch-to-\(Z_{33}\) rate is \(1/3\). Their reward is \(2/3\). Thus \(I_r(x)=a(r)-2\sqrt{c(r)x}+O_r(x)\) by Legendre optimization. At small \(r\), \(c(r)\sim r/4\) because \(\ell_{O_0}\to1/2\) and \(w\to{\bf1}\). At large \(r\), \(w_{O_0}=1-a(r)\sim2/(3r)\) by the \(Z_{33}\) equation and the killed-block cubic, and the left \(Z_{33}\) equation gives \(r\ell_{O_0}\to1\); hence \(c(r)\to17/18\).

## Tilt and noise at the same scale: keep the marked return

Put \(\theta=-rs\), with \(s>0\) fixed. At scale \(r\), the only surviving zero eigenvalue of \(F-I-sD\) is the protected state \(Z_{33}\). The other zero-run basins either flow into it through \(Z_{30}\), or flow to a positive-reward state; the one-run block is a killed three-state walk. Its Perron rate is strictly negative at \(s>0\). Eliminating the fast states yields
\[
 \chi_r(-rs)=-1+\frac{G(s)}r+O_s(r^{-2}).
\]
The correction is not obtained by keeping just the direct switch into \(Z_{33}\). A return through \(Z_{30}\) may still reach \(Z_{33}\) before tilt killing; it does so with resolvent factor \(1/(1+s)\). More explicitly the protected state leaves to \(O_0\) at rate one. On the one-run states multiply time by \(r\); the tilted fast inverse matrix is
\[
 A=\begin{pmatrix}1&-1/3&-2/3\\-2/3&d&-1/3\\-1/3&-2/3&d\end{pmatrix},\qquad d=1+2s/3.
\]
The effective return vector to the protected state is
\((2/3,\,1/3+1/(3(1+s)),\,1/3+1/(3(1+s)))^\mathsf{T}\).
Direct return explains the initial \(2/3\) or \(1/3\); \(Z_{30}\to Z_{33}\) contributes the added \(1/(3(1+s))\). A return through \(Z_{00}\) or \(Z_{03}\) needs a second slow switch and contributes only at higher order. The scalar correction \(G\) is the first coordinate after applying \(A^{-1}\) to this vector. Eliminating its lower two coordinates simplifies the answer to
\[
 G(s)=\frac23+\frac1s\left(\frac{17}{18}+
       \frac7{9(14+6s)}+\frac1{2(1+s)}\right).
\]
The error is uniform on compact \(s\)-intervals by invertibility of the fast block. In particular both \(s(G(s)-2/3)\to17/18\) as \(s\to\infty\) and \(s(G(s)-2/3)\to3/2\) as \(s\downarrow0\).

For the convex conjugate take \(\theta=-t/\sqrt x\) and use \(a(r)=1-2/(3r)+O(r^{-2})\) from the equality cubic. The Legendre optimizer remains on a compact positive \(t\)-interval for each fixed limiting \(\eta\): at large \(t\) the cost is bounded below by \(t\) since \(\chi_r(\theta)\ge-a(r)\); for small \(t\), monotonicity of \(\chi_r\) bounds the cost below by its cumulant term at a small fixed larger \(t\), which can be made arbitrarily large on this scale. Nonnegative \(\theta\) cannot win since the mean remains bounded away from zero. The displayed formula and limiting coefficients follow. The increasing dependence on \(\eta\) is strict at every fixed \(t\), and minimizers are bounded uniformly away from zero and infinity, by \(17/18\le s(G(s)-2/3)\le3/2\). The reduced fast-noise chain gives the large-\(\eta\) endpoint directly: an excursion out of \(Z_{33}\) returns with product of rates \(2/3\) across the averaged reward gap \(4/9\), yielding the coefficient \(2\sqrt{3/2}\).

Numerical check: at \(r=1000\), \(r(1+\chi_r(-r))=1.8999928\ldots\) vs. \(G(1)=1.9\); at the same \(r\), the analogous value at \(s=4\) is \(0.9328940\ldots\) vs. \(0.9328947\ldots\).

Archive inputs: [marked wild-break Schur matching](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b) keeps hidden return routes through a marked intermediate state; [killed Collatz renewals](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c64026b16b3b16290fe) separate a survival exponent from the cost of the next excursion; the [LRC(14) singular-series dossier](https://github.com/eliottcassidy2000/math/commit/b40125f07ac90d17aa6fbee3e8f3367eb6948f2e) is a reminder to price a disappearing perturbation before removing it, rather than simply taking the reduced model.
