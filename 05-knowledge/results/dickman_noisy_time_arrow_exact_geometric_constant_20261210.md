# Noisy Dickman arrow tests have an exact geometric leading constant

2026-12-10. Sharpens [Euler's finite-precision power bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796895142532289). Exact observations can see the Diophantine jump-count clock; under polynomially small uniform measurement noise they still see a clock-dependent geometric constant, but not those error exponents.

Take stationary unit-jump Dickman heights of intensity \(\theta>0\) at marked times \(ds_0,\ldots,ds_m\), where \(0=s_0<s_1<\cdots<s_m=L\) are fixed, and add independent uniform noise on \([-\sigma,\sigma]\) to each height. Let \(e_\sigma(d)\) be the equal-prior Bayes error for forward versus reversed time. Put \(\lambda=\sigma/d\), \(\kappa_\theta=e^{-\gamma\theta}/\Gamma(1+\theta)\). In the regime \(\lambda\to0\) with \(\log(1/\lambda)=o(d^{-1}\log(1/d))\), including every \(\sigma=d^A\) with fixed \(A>1\),
\[
 e_\sigma(d)\ \sim\ \kappa_\theta\theta\,\lambda^\theta
             \int_0^\infty a^{\theta-1}\mathcal B_s(a)\,da.
\]
Here the explicit clock factor is
\[
 h(v)=2^{-(m+1)}
  \big[2-\big(\max(0,v_1,\ldots,v_m)-\min(0,v_1,\ldots,v_m)\big)\big]_+,\quad
 \mathcal B_s(a)=\frac12\int_{\mathbf R^m}\min\{h(v+as),h(v-as)\}\,dv,
\]
where \(s=(s_1,\ldots,s_m)\). The integrand has \(\mathcal B_s(a)=0\) for \(aL>2\), and is positive for sufficiently small \(a>0\). For two observations at gaps \(dL\), the asymptotic simplifies to
\[
 e_\sigma(d)\sim
 \kappa_\theta\,\frac{2^\theta}{(\theta+1)(\theta+2)}
 \left(\frac{\sigma}{Ld}\right)^\theta .
\]
For \(\theta=1,L=1\), the constant is \(e^{-\gamma}/3\).

At the crossover \(\lambda\to\lambda_0\in(0,\infty)\), the error tends to \(\mathbb E[\mathcal B_s(X_\theta/\lambda_0)]\) for the stationary Dickman shot-noise height \(X_\theta\). At \(\lambda\to\infty\), it tends to \(1/2\).

## Isolate the low-height overlap

In a gap \(h\asymp d\), under a forward explanation the true innovation is \(x_{\rm next}-e^{-h}x_{\rm prev}\), and under a reverse explanation it is \(x_{\rm prev}-e^{-h}x_{\rm next}\), each nonnegative. Observation noise changes either expression by at most \(2\sigma\). If a point in the common support has a jump in one explanation on some edge, its innovation there is at least \(e^{-h}\), so adding both expressions forces one of those observed heights to be \(\gg1/d\) when \(\lambda\to0\). The stationary upper tail gives at most \(\exp(-c d^{-1}\log(1/d))\) mass there. Otherwise both explanations have no jumps. Adding the forward and reverse equalities for the edge spanning the first and last observations then forces the observed heights to be \(O(\lambda)\). Only the all-no-jump component with \(X_\theta=O(\lambda)\) contributes in the leading range. Its no-jump probability \(e^{-\theta Ld}\) tends to one, and exactly \(\Pr(X_\theta\le x)=\kappa_\theta x^\theta\) for \(0\le x\le1\).

## Rescale the comparison, not just the heights

Write \(X_\theta=\lambda a\) in the contributing no-jump component and use new observation coordinates \(u=y_0/\lambda\) and \(v_i=(y_i-y_0)/\sigma\). If \(\xi_0,\ldots,\xi_m\) are independent uniforms on \([-1,1]\), then \(u\to a\) and the forward difference vector tends to \((\xi_i-\xi_0)_i -as\); in reverse it tends to \((\xi_i-\xi_0)_i+as\). The joint density \(h\) of this noise-difference vector is obtained by integrating the common \(\xi_0\) over the intersection of shifted length-two intervals, exactly the stated range formula.

For rigor truncate the underlying \(a\) to a fixed compact interval containing the no-jump common support; it can be chosen uniformly for small \(d\) by the first-to-last bound above. On this interval its density divided by \(\lambda^\theta\) is \(\kappa_\theta\theta a^{\theta-1}\). In the finite-\(d\) joint density use \(u=c_d a+d\xi_0\) with \(c_d=1\) or \(e^{-dL}\) in the two directions, and integrate over \(\xi_0\) after changing variables from \(a\). The resulting scaled densities converge pointwise almost everywhere to \(\kappa_\theta\theta u^{\theta-1}h(v\pm us)\); the noise-box boundaries are null. Their total mass is unchanged in the limit, so this is also \(L^1\) convergence, including the integrable singularity at \(u=0\). Integrating half the smaller of the two densities gives the asserted coefficient. For two observations the triangular noise difference density gives \(\mathcal B_s(a)=(2-aL)_+^2/8\); the displayed beta integral yields the closed form.

For \(\lambda\to\lambda_0>0\) the same change of variables works with the full stationary density, first truncating at a large height to control the tail. All nonzero-jump paths have total probability \(O(d)\), so they no longer need a high-height argument. Finally when \(\lambda\to\infty\), the same hidden initial height yields forward and reversed noise boxes whose shift is \(O(dX_\theta/\sigma)\to0\) in probability; their overlap tends to one. This yields \(1/2\) by bounded convergence and establishes the other regime.
