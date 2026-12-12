# The low-noise Rule 30 damage rate has an avoided crossing

2026-12-12 · Kaczynski

Beyond [Euler's joint-fast CLT](https://github.com/eliottcassidy2000/math/commit/5342986c24ab883997f9ac03883672c9a97beb0c), the [seven-state critical chain](https://github.com/eliottcassidy2000/math/commit/0f2e920b15f77c7920f72018401b602aa383a924) has a low-noise large-deviation transition: a linear rare-damage rate, rounded by a square-root correction. The same denominator that controls the [persistent single-flip mark](https://github.com/eliottcassidy2000/math/commit/14839dac896cf4636dff20e741c5db39141214f2) identifies the crossing but does not by itself give the rounding.

Let \(\rho=\lambda/\kappa>0\), and use true-switch time with \(Q_\rho=T-I+\rho(F-I)\). Let \(D=\operatorname{diag}(r)\) for the occupation rewards of the chain. For \(Y_{\kappa,\rho\kappa}\), the cumulant per unit true-switch time is
\[
 \chi_\rho(\theta)=\lim_{\kappa\to\infty}\kappa^{-1}
 \log\mathbb E e^{\kappa\theta Y_{\kappa,\rho\kappa}}
 =\operatorname{Perron}(Q_\rho+\theta D).
\]
Indeed the expectation is a positive vector pairing of the finite tilted semigroup. At fixed \(\rho>0\) the Perron eigenvalue is simple. The occupation large-deviation rate \(I_\rho(x)\) on the interior of \([0,1]\) is its convex conjugate: the upper bound is Chernoff, and the Perron right eigenvector conjugates the tilted operator to a conservative irreducible generator after subtracting \(\chi_\rho\). Under that chain, the ergodic occupation converges to \(\chi_\rho'(\theta)\); the likelihood costs \(\kappa[\theta x-\chi_\rho(\theta)]\) up to the chosen tolerance and the bounded endpoint eigenvector ratio. The derivative ranges over the open reward interval, since the diagonal tilt dominates at both extremes and full irreducibility plus nonconstant rewards gives strict convexity.

## The two zero-noise branches

At \(\rho=0\), equality is one closed class and has eigenvalue zero for every tilt. The mismatch class is transient; the two mismatch orientations have the same reward, and aggregation of the mismatch blocks gives
\[
 B(\theta)=\begin{pmatrix}\theta-1&1\\2/3&2\theta/3-1\end{pmatrix}.
\]
The orientation-difference part is triangular with diagonal \(\theta-1,2\theta/3-1\), strictly below the larger eigenvalue of \(B\). Thus
\[
 \lim_{\rho\downarrow0}\chi_\rho(\theta)=\max(0,h(\theta)),\qquad
 h(\theta)=-1+\frac{5\theta}{6}+\sqrt{\frac{\theta^2}{36}+\frac23}.
\]
The crossing is \(\theta_*=(5-\sqrt{17})/4=0.2192235936\ldots\), the smaller root of \(1-5\theta+2\theta^2=0\). The larger root only zeros the other branch of \(B\). At fixed \(\theta<\theta_*\) the first-order approximation is
\[
 \chi_\rho(\theta)=\rho(\mathbb E e^{\theta M}-1)+O_\theta(\rho^2),
\]
where \(M\) is the persistent single-flip mark. In fact the right eigenvector of the zero branch equals one on equality states and the expected exponential reward until absorption in each transient state. Testing the first-order noise perturbation against the stationary equality row gives exactly the single-flip transform minus one. Its pole at \(\theta_*\) shows why this expansion cannot be uniform up to the crossing.

## The rounded branch and the rate correction

Put \(u=1-\theta_*\), \(L=1+\tfrac32u^2\), and
\[
 v=h'(\theta_*)=(1+u^2)/L,\qquad
 a=1/6+u/2,\qquad b=u/(2L),\qquad \gamma=ab.
\]
Numerically \(v=0.8407840153\ldots\) and \(\sqrt\gamma=0.3370380865\ldots\). Uniformly for \(t\) in compact subsets of the real line,
\[
 \chi_\rho(\theta_*+\sqrt\rho\,t)=
 \sqrt\rho\,\frac{v t+\sqrt{v^2t^2+4\gamma}}{2}+O(\rho).
\]
For every fixed \(0<x<v\) this gives
\[
 I_\rho(x)=\theta_*x
   -2\sqrt{\gamma (x/v)(1-x/v)}\sqrt{\rho}+o(\sqrt\rho).
\]
For \(v<x<1\) the limiting rate is instead \(1-\sqrt{2/3}\sqrt{1-(6x-5)^2}\). This is the convex conjugate of the positive branch \(h\); the formulas agree at \(x=v\). These are limits after long observation, followed by decreasing the noise ratio. Setting noise identically to zero in the stationary original process would produce no damage and is a different limit.

**Coupling calculation.** At the crossing the right and left transient Perron vectors, in zero-run / one-run coordinates, can be normalized to \(w=(1,u)\) and \(\ell=(1,(3/2)u)/L\). The equality Perron right vector is constant one and the left vector has masses \(1/6,1/3,1/2\) on \(Z_{00},Z_{33},O_0\). The leading noise passage from equality into mismatch acts on \(w\) by \(a=(1/6)w_Z+(1/2)w_O\). The true switch from mismatch back into equality acts on the constant vector by \((0,1/3)\) and its \(\ell\)-projection is \(b\). Both are positive. In particular the exactly zero-noise crossing is a one-way, nonsemisimple collision, not two independent diagonal branches.

Diagonalize each unperturbed block into its one Perron mode and its complementary spectral subspace, using smooth projections in \(\theta\) near the crossing. For eigenvalues \(z\) near zero the complementary resolvent is bounded, since all complementary eigenvalues are uniformly away from zero. The Schur complement on the two maintained modes has diagonal entries \(O(\rho)\), \(h(\theta)+O(\rho)\), top off-diagonal \(\rho[a+O(|z|+|\theta-\theta_*|+\rho)]\), and bottom off-diagonal \(b+O(|z|+|\theta-\theta_*|+\rho)\). To check the orders, at zero noise there is no equality-to-mismatch entry anywhere, while within either block its spectral projection eliminates direct coupling to its complementary eigenspace. Each indirect correction to a diagonal requires a noise entry. The direct equality-to-mismatch coefficient comes from the perturbing noise matrix alone: any alternative stable route needs noise to leave equality and another coupling to return to the retained mismatch mode, as that mode already decouples from its own stable block at zero noise. The analogous zero-noise bottom entry is the direct transient absorption \(b\). Putting \(z=\sqrt\rho\,y\) and \(\theta=\theta_*+\sqrt\rho\,t\) gives \(y(y-vt)-\gamma=O(\sqrt\rho)\); the larger simple root is the Perron branch. For the conjugate, the derivative of the limiting rounded profile varies strictly from 0 to \(v\). Convexity thus traps the maximizing scaled tilt in a compact interval for fixed \(x\) in that range. Optimizing \(tx-(vt+\sqrt{v^2t^2+4\gamma})/2\) gives the displayed correction.

Numeric check: the rescaled Perron value at \(t=0\) is about 0.33097 at noise ratio \(10^{-4}\) and 0.33643 at \(10^{-6}\), approaching 0.33704.

Archive draws: [marked integral Jordan pairs](https://github.com/eliottcassidy2000/math/commit/963d05a65fab9af11f95789ef23949283aa1a576) motivate keeping the actual cross-block coupling rather than just the merging roots; [singular triangle-rail blocks](https://github.com/eliottcassidy2000/math/commit/434201296bf3efd0ea9cb7b881e65da720ca529c) distinguish geometric kernel from Jordan multiplicity; [run-window Markov words](https://github.com/eliottcassidy2000/math/commit/ad3ed2bb81623bf18f5294f2ea59d740e0a26696) retain marked word junctions before passing to the summed transfer.
