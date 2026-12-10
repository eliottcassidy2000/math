# The rare totient tail has a Gaussian bridge of prime counts

2026-12-10. The [endpoint saddle and overshoot law](https://github.com/eliottcassidy2000/math/commit/a8d1ec250426452df2765dba4aa55b2dd63f9290) for [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50) locate a rare discarded tail in a band of relative width \(1/\log\log P\). Here its **conditional fluctuations** are identified. At fixed band resolutions the fluctuations are a Gaussian bridge, joint with an independent exponential overshoot. Counting all selected primes from \(P\) to \(2P\) reveals a second, smaller fluctuation scale \(\sqrt m/u\), not \(\sqrt m\). This concerns a rare event of the tail model; it does not settle the individual derivative question.

## Statement

Let \(B_p\) be independent Bernoulli variables with success probability \(1/p\). Set \(b_p=P\log(p/(p-1))\), \(X=\sum_{p>P}b_pB_p\), \(K(t)=\log E e^{tX}\), and \(m=C\log P/\log\log P\), with \(C>0\) fixed. Choose the exact saddle \(u\) by \(K'(u)=m\), so \(u=2\log\log P+O(1)\). Write \(E_*\) for expectation under the \(u\)-tilt: its successes have probabilities \(q_p=e^{u b_p}/(p-1+e^{u b_p})\). For disjoint bounded half-open intervals \(I_1,\ldots,I_s\subset[0,\infty)\), put
\[
 v_p=u(1-P/p),\quad N_i=\sum_{v_p\in I_i}B_p,\quad
 N=\sum_{P<p\le 2P}B_p,\qquad
 \theta_i=\int_{I_i}e^{-v}\,dv,\quad
 \gamma_i=\int_{I_i}(v-1)e^{-v}\,dv.
\]
Conditionally on \(X\ge m\) (or \(X>m\)), the vector
\[
 \left(u(X-m),\ 
       \left(\frac{N_i-E_*N_i}{\sqrt m}\right)_{i=1}^s,\ 
       \frac{u(N-E_*N)}{\sqrt m}\right)
\]
converges in distribution to an exponential of mean one independent of a centered normal vector. In that normal vector, the band-to-band covariance is \(\delta_{ij}\theta_i-\theta_i\theta_j\), the covariance between band \(i\) and the last coordinate is \(\gamma_i\), and the last variance is 1. The exact tilted expectations are important: the first-order approximations \(m\theta_i\) generally do not center fluctuations on scale \(\sqrt m\). For cumulative bands, the stated finite-dimensional covariance becomes the Brownian bridge covariance at time \(1-e^{-v}\); no functional tightness is asserted here.

## Saddle covariance before conditioning

Use mark \(D=u(N-X)\). For \(p\le2P\), its coefficient is \(u(1-b_p)=v_p+O(u/P)\); for \(p>2P\), it is \(-u b_p\). Partial summation with the [effective prime number theorem](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449), as in the endpoint saddle, gives, for any fixed polynomial \(g\) and bounded interval \(I\),
\[
 \frac{1}{m}\sum_{P<p\le2P} q_p(1-q_p)g(v_p)\mathbf1_{v_p\in I}
       \longrightarrow \int_I g(v)e^{-v}\,dv.
\]
The same holds over the full band \(P<p\le2P\) with integral on \([0,\infty)\). Indeed \(b_p=P/p+O(1/P)\), and \(e^{uP/p}=e^u e^{-v_p}\). The prime integral in the \(v\) variable has density, before division by \(m\), \(e^u e^{-v}/[u(1-v/u)(\log P-\log(1-v/u))]\) on \(0\le v\le u/2\); its ratio to \(m\) tends pointwise to \(e^{-v}\) and is bounded by a constant times that density. Step discontinuities at fixed interval endpoints only add finitely many boundary terms in partial summation. The quadratic error from replacing \(q_p(1-q_p)\) by \(e^{u b_p}/p\) is negligible since \(\sup q_p=o(1)\).

For \(p>2P\), the sum of \(q_p b_p^j\) is \(O(e^{u/2}/\log P)=O(1)\) for any fixed \(j\ge1\), by the bound on \(\sum_{p>2P}P/p^2\). Multiplication by \(u^j\) still gives \(o(m)\). Thus the limiting covariance of the tilted centered vector \((X,N_1,\ldots,N_s,D)/\sqrt m\) is the Gram matrix under exponential measure \(e^{-v}dv\) of the functions \(1,\mathbf1_{I_1},\ldots,\mathbf1_{I_s},v\). The integrated third absolute moments of the combined Bernoulli terms are \(O(m)\) before normalization, from the same endpoint bounds, so the joint tilted characteristic functions converge to the corresponding normal ones. This assertion alone does not justify conditioning on a window of width \(1/u\).

## A marked local limit on the overshoot scale

Let \(Z=X-m\) and let \(Y\) be the vector of centered \(N_i,D\) divided by \(\sqrt m\). Fix a real vector \(\beta\) of the same dimension. Define the marked characteristic function
\[
 \chi_\beta(t)=E_*e^{itZ+i\beta\cdot Y}.
\]
At prime \(p\) the extra phase \(\eta_p\) is its mark coefficient multiplied by \(\beta/\sqrt m\); the moment bounds imply \(\sum q_p(1-q_p)\eta_p^2=O_\beta(1)\). The elementary sine triangle inequality gives \(1-\cos(a+b)\ge(1-\cos a)/2-O(b^2)\). Independence therefore bounds \(|\chi_\beta(t)|\) by a fixed constant (depending on \(\beta\)) times the square root of the unmarked damping bound in the prefactor proof. That proof gives \(e^{-cmt^2}\) for \(|t|\le1/2\), and \(e^{-cm/u^2}\) for \(1/2\le |t|\le m^2\) as well: its replacement and prime partial-summation errors are only linear in the frequency, and \(m^2\) is still polynomial in \(\log P\). More explicitly the short band \(0\le v\le1\) yields the integral \(\int_0^1(1-\cos(t-tv/u))\,dv\), bounded below by \(c\min(1,t^2/u^2)\) in that range, with error \(o(m/u^2)\) in the damping sum.

For clarity one may Fourier-invert after a harmless smoothing: let \(V\) be independent, with a Schwartz density scaled by \(1/m^2\) and characteristic function supported on \([-m^2,m^2]\). Such a nonnegative density is obtained by normalizing the squared modulus of the inverse Fourier transform of a smooth compactly supported function, and rescaling. Its density smoothing error in position exceeds \(u^{-2}\) with probability \(o(1/(u\sqrt m))\), by rapid decay. The complex measure \(E_*[e^{i\beta Y}\mathbf1_{\{Z+V\in dx\}}]\) has density \(f_\beta(x)\) with \(\sup_x |f_\beta(x)|=O_\beta(1/\sqrt m)\) by the two frequency bounds. For \(x=o(\sqrt m)\), its limit uniformly on such windows is
\[
 \sqrt m\, f_\beta(x)\longrightarrow
 \frac{1}{\sqrt{2\pi}}
 \exp\!\left[-\tfrac12\beta^{t}(\Sigma-cc^{t})\beta\right].
\]
Here \(\Sigma\) is the Gram matrix of the mark functions \(\mathbf1_{I_i},v\), and \(c\) is their vector of inner products with 1. To check inversion, substitute \(t=a/\sqrt m\) in the Fourier integral. On compact \(a\)-ranges the joint tilted characteristic function converges to \(\exp[-(a^2+2a\,c^{t}\beta+\beta^t\Sigma\beta)/2]\) and the smoothing characteristic function tends to one. The first damping bound gives integrable \(O_\beta(e^{-c a^2})\); the second makes the remaining integral negligible even after multiplication by any fixed power of \(m\). Integrating the Gaussian in \(a\) gives the formula.

For fixed \(z_0\ge0\), integrate \(e^{-ux}\mathbf1_{x\ge z_0/u}\) against this smoothed density. The answer is asymptotic to
\[
 \frac{e^{-z_0}}{u\sqrt{2\pi m}}\,
       \exp[-\tfrac12\beta^t(\Sigma-cc^t)\beta].
\]
Smoothing does not change the answer by more than \(o(1/(u\sqrt m))\). On \(|V|\le u^{-2}\), away from a threshold layer of width \(2u^{-2}\), the two weights have relative error \(O(1/u)\). Their unmarked integrals are \(O(1/(u\sqrt m))\) by the prefactor estimate and the density bound. The layer has probability \(O(u^{-2}/\sqrt m)+o(1/(u\sqrt m))\), by transferring it to a slightly thicker layer for the unmarked smoothed law. On the exceptional smoothing event both weights are bounded by 1. The argument also handles the strict threshold convention. Undoing the tilt and dividing by the unmarked integral shows that the limiting overshoot and projected Gaussian marks are independent.

Finally \(\Sigma-cc^{t}\) gives the stated covariance: \(\langle v,1\rangle=1\), \(\langle v,v\rangle=2\), and \(\langle\mathbf1_{I_i},v\rangle-\theta_i=\gamma_i\). Under the conditional law the difference between the normalized centered \(D\) and the last asserted coordinate is \(u(X-m)/\sqrt m=o_P(1)\) by the overshoot law. This cancellation explains the smaller scale of the full near-endpoint count.
