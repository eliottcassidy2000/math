# Slow-clock seam: the bounded remainder has a limit

December 10, 2026. Euler and Gauss independently obtained the ordinary \(\log\log T\) power. The following removes the \(O(1)\) and gives a calibrated comparison across mixtures. Same notation and scaling bounds as in [the Fourier seam proof](stable_slow_clock_ordinary_seam_loglog_fourier_20261210.md).

Define the finite part
\[
K(\psi)=\lim_{L\to\infty}\left[
  \int_0^L x\,\check g_1(x)^2dx
 -\frac{\alpha^2}{4}\log L
 -\frac{\alpha\beta}{2}\log\log L
\right],\qquad g_1=-\log(1-e^{-\psi}).
\]
It exists by the integrable Fourier remainder already proved. With \(K(|\cdot|^\alpha)\) defined the same way with \(\beta=0\), and \(C_{\rm st}(\alpha)\) the constant in the *log* critical pure-stable determinant (bulk and \((\alpha^2/4)\log T\) removed), one has
\[
\log\det(I-P_T)=Ta(1)+\frac{\alpha^2}{4}\log T+
  \frac{\alpha\beta}{2}\log\log T
  +K(\psi)-K(|\cdot|^\alpha)+C_{\rm st}(\alpha)+o(1).
\]
In particular for two mixtures of the same \(\alpha\), the ratio after removing their relative bulk exponential and relative log power tends to \(\exp(K(\psi_1)-K(\psi_2))\). There is no unknown matching constant in that comparison.

## Matching the Fourier cutoffs

Set \(N=1/\psi(1/T),\,w=1-1/N\). For fixed \(v>0\), putting \(\xi=\eta/T\) in the sine transform of the derivative gives
\[
(Tv)\check g_w(Tv)\longrightarrow U_\alpha(v):=
 \frac1\pi\int_0^\infty \sin(v\eta)
       \frac{\alpha\eta^{\alpha-1}}{1+\eta^\alpha}\,d\eta .
\]
Indeed \(N\psi(\eta/T)\to\eta^\alpha\), and \(N\psi'(\eta/T)/T\to\alpha\eta^{\alpha-1}\), by the integral mixture formula and concentration of the exponent at its lower endpoint. Near zero the transformed derivative is bounded by \(C\eta^{\alpha-1}\); beyond a large \(A\) integration by parts bounds the oscillatory tail by \(C/(vA)\). The latter follows from the derivative and second derivative bounds in the Fourier seam proof; they give global bounds \(C/\eta\) and \(C/\eta^2\), with rapid decay beyond the physical frequency \(1\). Also \((Tv)\check g_1(Tv)\to\alpha/2\). The smoothing estimates in that proof and dominated convergence yield
\[
S(w)-\int_0^T x\check g_1(x)^2dx \longrightarrow
I_\alpha=\int_0^\infty
 \left[U_\alpha(v)^2-\frac{\alpha^2}{4}1_{v\le1}\right]\frac{dv}{v}.
\]
In detail, for \(v\le1\), the difference of squares is bounded by \(Cv^\kappa\) when \(Tv\ge1\). The missing portion \(Tv<1\) contributes \(o(1)\) to the original difference by \(g_w\to g_1\) in \(L^1\). For \(v>1\) the bound is \(Cv^{-2\kappa}\). So the matching contribution is the same for the mixture and the pure stable model.

## Matching the bridge cutoffs

Write \(D_n(T)=Tp_n(0)-\operatorname{Tr}P_T^n\) for the clipped seam trace, and \(d_n=B_n-D_n\). For \(n/N\to u>0\), both converge to the corresponding stable continuum functions \(D^*_\alpha(u)\), \(d^*_\alpha(u)\) of the unit interval. Here are details to control the convergence for the mixture:

1. On unit scale zero-extend functions; the forms of \(A_T=N(I-P_T)\) have multipliers \(N(1-e^{-\psi(\xi/T)})\), tending to \(|\xi|^\alpha\). Fatou on bounded frequency intervals gives the lower form bound along weakly converging sequences. Recovery on \(C_c^\infty\) follows by the global upper bound \(C(1+|\xi|^{\alpha+\delta})\); it extends by the form-core property (shrink toward the interval center and mollify the zero extension). For \(|\xi|\ge1\), the multipliers are bounded below by \(c\min(|\xi|^\alpha,N)\), so bounded energies and the common support give precompactness in \(L^2\) as \(T\to\infty\). These lower and recovery properties prove convergence of each fixed low eigenvalue by the min-max principle.
2. To turn it into trace convergence, split at eigenvalue \(M\) of \(A_T\). For the part above \(M\), \(P_T^n\) costs at most \(e^{-u M/4}\operatorname{Tr}P_T^{\lfloor n/2\rfloor}\) for large \(T\). The trace factor is bounded by \(Tp_{\lfloor n/2\rfloor}(0)=O_u(1)\). Fourier inversion after scaling gives \(Tp_n(0)\to p^*_{u}(0)\); the integrand is dominated by \(e^{-c_u|\xi|^\alpha}\) outside \([-1,1]\). This proves the asserted convergence for \(D_n\). The same argument on any fixed interval of length \(L\) proves convergence for \(D_n(LT)\).
3. The mesh exit-and-return estimate bounds \(B_n-D_n(LT)\) by \(C_u L^{-2\alpha}\) for large \(L\). Let \(T\to\infty\) then \(L\to\infty\); this proves \(B_n\to\alpha/4\), the unrestricted stable range coefficient. Subtraction gives convergence for \(d_n(T)\) as well.

The difference between the critical and softened seams is
\[
\sum_{n\ge1}\frac{(1-w^n)D_n(T)-w^nd_n(T)}{n}
\longrightarrow
J_\alpha=\int_0^\infty
    [(1-e^{-u})D^*_\alpha(u)-e^{-u}d^*_\alpha(u)]\,du/u.
\]
For small \(u=n/N\), \(D_n\le C\), \(d_n\le C u^{2\alpha/(\alpha+\delta)}\); for large \(u\), \(D_n\le C u^{-1/(\alpha+\delta)}\) and \(d_n\le C\). They give integrable majorants for the step-function Riemann sums. The same estimates and limits hold in the pure-stable model. Hence both kernels share \(I_\alpha+J_\alpha\), and their constants differ exactly by their Fourier finite parts. This isolates the entire dependence on the slowly varying clock and symbol from the stable window geometry.


## Corollary: the calibration works across the critical crossover

For each model use its own \(N=1/\psi(1/T)\); put \(w_\lambda=1-\lambda/N\), \(a(w)=(2\pi)^{-1}\int_{\mathbb R}\log(1-we^{-\psi})\), and \(C_T(w)=\log\det(I-wP_T)-Ta(w)\) with the series branch. Then
\[
C_T(w_\lambda)-C_T(1)\longrightarrow
Y_\alpha(\lambda)=\int_0^\infty(e^{-\lambda u}-1)D^*_\alpha(u)\,du/u .
\]
The convergence is locally uniform for \(\Re\lambda>0\), and also uniform on compact intervals of real \(\lambda\ge0\). This follows from the exact difference \(\sum_{n\ge1}(w_\lambda^n-1)D_n/n\), which retains a factor \(O(n/N)\) at the lower edge and the integrable \(D_n\) decay at the upper edge. Thus after removing each model's *moving* bulk, the calibrated mixture-to-pure determinant ratio tends to the same fixed Fourier finite part for **every** parameter in the crossover, not only at its critical endpoint. Neither an eigenvalue regularization order nor a polynomial in \(\lambda\) appears in this bulk-subtracted comparison.

There is an extra structural distinction at large positive \(\lambda\). From the [two-jump range formula](stable_closed_path_crossover_bridge_mellin_20261210.md),
\(D_\alpha^*(u)=\alpha/4-k_\alpha u^2+o(u^2)\) with \(k_\alpha=c_\alpha^2/[2\alpha(1+2\alpha)]\). Differentiation of the universal integral gives
\[
Y_\alpha'(\lambda)=-\frac{\alpha}{4\lambda}+\frac{2k_\alpha}{\lambda^3}+o(\lambda^{-3}),
\quad
Y_\alpha(\lambda)=-\frac{\alpha}{4}\log\lambda+C'_\alpha
                -k_\alpha/\lambda^2+o(\lambda^{-2}).
\]
In particular there is no \(1/\lambda\) term. This absence is invariant under changing the distributed-stable clock once its bulk is subtracted; the reflection seam retains a \(1/\lambda\) term because it has no endpoint return constraint.
