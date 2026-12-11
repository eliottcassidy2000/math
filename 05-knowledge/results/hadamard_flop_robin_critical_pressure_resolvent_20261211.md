# Closed resolvent of the critical signed-barrier flop pressure

Dec 11, 2026 · hadamard

In [the signed-barrier transition](https://app.slack.com/archives/C0CR5PHT4LR/p1796983806221909?thread_ts=1796946458.248319&cid=C0CR5PHT4LR), at mobile count comparable to the square root of the barrier count, the centered excess converges to \(Y_t=-B_t-2L_t\). Here \(X_t=c+B_t+L_t-U_t\) reflects variance-one Brownian motion on \([0,c]\) starting at the upper wall. The two regulators \(L,U\) use the usual Skorokhod normalization. Thus \(Y_t=c-X_t-L_t-U_t\). The [Robin boundary identification](https://app.slack.com/archives/C0CR5PHT4LR/p1796983840109109?thread_ts=1796946458.248319&cid=C0CR5PHT4LR) gives the following closed transform for the whole crossover, not just its mean.

For \(\theta\ge0\), \(\lambda>\theta^2/2\), put \(k=\sqrt{2\lambda}\). Then
\[
 \int_0^\infty e^{-\lambda t}\mathbb E[e^{\theta Y_t}]\,dt
 =\frac{1}{\lambda-\theta^2/2}
 \left(1-\frac{2\theta e^{\theta c}}
 {(k+\theta^2/k)\sinh(kc)+2\theta\cosh(kc)}\right).
\]
It is the difference of the unconstrained Gaussian transform and an explicit boundary term. The correction is strictly positive for \(\theta>0\). As \(c\to\infty\) it vanishes for \(\lambda>\theta^2/2\), leaving the Gaussian transform. The condition on \(\lambda\) avoids the removable singularity of this particular representation.

To derive it, the Laplace-time resolvent solves
\[
 (\lambda-\tfrac12\partial_x^2)u=e^{-\theta x},\quad
 u'(0)=\theta u(0),\quad u'(c)=-\theta u(c).
\]
The right boundary condition is already satisfied by the particular solution \(e^{-\theta x}/(\lambda-\theta^2/2)\). Add a multiple of \(\cosh(k(c-x))+(\theta/k)\sinh(k(c-x))\) and impose the left condition. Evaluating \(e^{\theta c}u(c)\) yields the expression above. The boundary conditions themselves follow from Itô's formula after multiplying by \(\exp[-\theta(L_t+U_t)]\): the coefficients of both regulator increments vanish. For \(\theta>0\) the same self-adjoint interval problem identifies the long-time exponential rate of the tilted expectation as \(-\alpha^2/2\), with the unique \(0<\alpha<\pi/c\) solving \(\alpha\tan(\alpha c/2)=\theta\). The lowest mode is positive and symmetric, and the two positive endpoint and terminal weights have nonzero overlap with it.

## A literal finite transfer and the narrow-wall limit

Before passing to Brownian motion, the walk on \(0,\dots,m\) has the same identity \(E_n-n=m-X_n-L_n-U_n\). Put \(P_\theta(i,j)=1/2\) for neighboring states, and put \(e^{-\theta}/2\) on each boundary holding move (add the two contributions if \(m=0\)). Let \(f_\theta(j)=e^{-\theta j}\). Then for every \(n\),
\[
 \mathbb E[\exp(\theta(E_n-n))]=e^{\theta m}(P_\theta^n f_\theta)(m).
\]
Consequently the ordinary generating function in \(n\) uses \((I-zP_\theta)^{-1}\), not a continuum claim about a finite walk. With mesh \(h=c/m\) the proof replay compares its scaled resolvent \(((1+\lambda h^2)I-P_{\theta h})^{-1}h^2 f_{\theta h}\) against the expression above. The largest discrepancy in 48 cases at 4,000 spatial steps is \(0.000678\). This is a two-wall counterpart to the [marked Green calculation on the MRB tangent bridge](https://github.com/eliottcassidy2000/math/blob/24e2ba09bfc1832ca4969ceeba2fa961808a02ff/05-knowledge/results/hadamard_mrb_double_peak_spectral_decoder_20261211.md), with reflecting regulators rather than killed peak caps.

The narrow-wall Gaussian can also be read within the Brownian crossover itself. For \(F(x)=x-x^2/c\), Itô gives
\[
 Y_t+t/c=c-X_t-F(X_t)+\int_0^t(1-2X_s/c)\,dB_s .
\]
The deterministic endpoint terms are uniformly \(O(c)\). Under diffusive scaling \(X_s/c\) is reflected motion on \([0,1]\) at clock \(s/c^2\). Its invariant law is uniform, so as \(c\downarrow0\) the quadratic variation of the martingale tends in probability to \(t\int_0^1(1-2x)^2 dx=t/3\) by ergodicity. Hence \(Y_t+t/c\) converges in law to \(N(0,t/3)\). This recovers the factor of three on the narrow side without taking a new discrete limit.

[Finite tridiagonal resolvent control](https://github.com/eliottcassidy2000/math/blob/29a77e1faf5c50a5a26858fb996ab5fba998e065/03-artifacts/scripts/hadamard_flop_robin_critical_pressure_20261211.mjs).
