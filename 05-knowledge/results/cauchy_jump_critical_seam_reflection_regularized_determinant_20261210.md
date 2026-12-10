# The Cauchy-jump analogue: different reflection powers and a regularized critical determinant

The [sech parity window](artin_parity_critical_determinant_diffusive_crossover_20261210.md) has diffusive Dirichlet scaling, a critical factor \(T\), and a trace-class Green limit. To separate what comes from the closed-walk seam from what comes from finite variance, replace the normalized sech step by the **Cauchy step**
\[
 p(x)=\frac1{\pi(1+x^2)},\qquad \widehat p(y)=e^{-|y|}.
\]
Let \(P_T\) be its convolution restricted to \([0,T]\), \(J\) midpoint reflection, \(D_T(w)=\det(I-wP_T)\), and \(D_\pm(T)\) its two reflection-sheet determinants at \(w=1\). The analogous positive operator is no longer diffusive. Nevertheless the same bridge geometry gives
\[
 \begin{aligned}
 D_T(1)&\sim C\,T^{1/4}e^{-\pi T/6},\\
 D_+(T)/D_-(T)&\sim C_J\,T^{-1/2},
 \end{aligned}
\]
with positive constants specified below. Hence the symmetric sheet has power \(-1/8\), and the antisymmetric sheet has power \(3/8\), with common exponential rate \(e^{-\pi T/12}\). The critical crossover uses a **regularized** determinant of the killed Cauchy Green operator; an ordinary Dirichlet product would lose a logarithm. This is a comparison model for the parity problem, not a change of its gamma symbol. For the general singular-symbol setting see [Basor--Widom](https://arxiv.org/abs/math/0205198).

## Exact range coefficients and their limiting value

The Cauchy convolution iterates are \(p_n(x)=n/[\pi(n^2+x^2)]\). As in the [closed-bridge calculation](artin_parity_seam_all_moments_bridge_and_fredholm_20261210.md), let \(R_n\) be the partial-sum range of a string of \(n\) steps conditioned by density to return to zero. Set \(B_n=p_n(0)\mathbb E R_n\) and \(D_n(T)=p_n(0)\mathbb E\min(R_n,T)\). Then
\[
 \operatorname{Tr}P_T^n=T/(\pi n)-D_n(T).
\]
Spitzer's exchangeable bridge identity and a one-variable integral give
\[
 B_n=2\sum_{j<n}\frac1j\int_0^\infty x p_j(x)p_{n-j}(x)\,dx
     =\frac1{\pi^2}\sum_{j=1}^{n-1}
       \frac{\log((n-j)/j)}{n-2j},
\]
using the continuous value at \(j=n/2\). Indeed for \(k\ne j\) the integral is \(jk\log(k/j)/[\pi^2(k^2-j^2)]\), and the sum symmetrizes. The Riemann sum gives
\[
 B_n=\frac14+O(\log(2n)/n):
 \quad \int_0^1\frac{\log((1-u)/u)}{1-2u}\,du
      =2\sum_{r\ge0}(2r+1)^{-2}=\frac{\pi^2}4 .
\]
The endpoint error follows from monotonicity on each half and integration of the logarithmic singularity over its first cell. Put \(B_1=0\).

For small trace orders, the bridge clipping loss satisfies \(B_n-D_n(T)=O(n/T)\) for \(n\le T\). At a first crossing of height \(\pm y\) in the first half of the walk, the remainder's return density is at most \(C n/y^2\), while \(p_n(0)=1/(\pi n)\). Summing over first crossing events gives a bridge maximum tail \(O((n/y)^2)\); use reversal for the other half and \(R_n\le2\max|S_j|\). Integrate \(y\) from \(T\) to infinity to get the stated clipping bound. For \(n\ge T\), \(D_n(T)\le T/(\pi n)\).

## The edge is the killed Cauchy operator

On the unit interval after dilation, set \(A_T=T(I-\widetilde P_T)\). Its zero-extension Fourier symbol is \(T(1-e^{-|y|/T})\), which converges to \(|y|\) and is bounded below by a fixed multiple of \(\min(|y|,T)\). Let \(A\) be the Dirichlet-exterior operator with symbol \(|y|\) (the killed Cauchy generator). Fixed low eigenvalues of \(A_T\) converge to those of \(A\), and spectral subspaces converge at gaps. The proof is the [same min--max compactness as for the diffusive edge](artin_parity_kernel_carleman_sturm_liouville_both_edges_20261210.md): bounded energy forces tight Fourier tails, unit-interval support gives time tightness, and Fatou identifies the limiting fractional energy. Smooth interior tests give the upper bounds (shrink support slightly, then mollify in the full-line \(H^{1/2}\) norm). The same argument holds in either reflection sheet.

A simple counting bound supplies uniform spectral tails: if a \(d\)-dimensional subspace has Rayleigh quotient for \(\widetilde P_T\) at least \(1-\epsilon\) with \(0<\epsilon<1/4\), at least half of every unit vector's Fourier mass lies in \(|y|\le C T\epsilon\). Bessel's inequality for the Fourier evaluation of an orthonormal basis then gives \(d\ll T\epsilon\). Thus in the high band the \(j\)-th gap is \(\gg j/T\); outside it the eigenvalues are bounded below one by a fixed gap. Also \(\operatorname{Tr}P_T=T/\pi\). These facts imply
\[
 \operatorname{Tr}P_T^{\lfloor uT\rfloor}\to H(u):=\operatorname{Tr}e^{-uA},
 \qquad
 \operatorname{Tr}(JP_T^{\lfloor uT\rfloor})\to H_J(u):=\operatorname{Tr}(Je^{-uA})
\]
for fixed \(u>0\), with exponential tail bounds uniformly for \(u\ge1\). For the reflected limit use the two parity spaces.

## Absolute and reflected critical seams

Expansion in positive trace powers is valid because \(\|P_T\|<1\); a norm-one eigenvector would require Fourier support at the singleton \(y=0\). The bulk term is \(-T\sum p_n(0)/n=-\pi T/6\). If \(F(u)=1/(\pi u)-H(u)\), the small-order clipping bound and large-order \(D_n\) bound justify the Riemann sum after subtracting \(B_n{\bf1}_{n\le T}\). This gives
\[
 \log C=\frac{\gamma}{4}+
 \sum_{n\ge1}\frac{B_n-1/4}{n}
 +\int_0^\infty \left(F(u)-\tfrac14{\bf1}_{u\le1}\right)\frac{du}{u}.
\]
The tail bounds and the \(B_n\) estimate above ensure convergence.

For the reflected trace, changing variables to the unconditioned increments fixes the start at \((T-S_n)/2\) and gives Jacobian \(1/2\). Hence
\[
 \operatorname{Tr}(JP_T^n)=\tfrac12
 \Pr\{\max_{0\le j\le n}|S_j-S_n/2|\le T/2\}.
\]
For \(n\le T\), its deficit from \(1/2\) is \(O(n/T)\) by the symmetric-walk maximal inequality and the Cauchy tail of \(S_n\) (scale \(n\)). For \(n\ge T\) it is \(O(T/n)\) by the necessary condition \(|S_n|\le T\). Subtraction of \(\tfrac12{\bf1}_{n\le T}\) therefore gives
\[
 \log C_J=-\frac{\gamma}{2}
  -\int_0^\infty\left(H_J(u)-\tfrac12{\bf1}_{u\le1}\right)\frac{du}{u}.
\]
In the reflection ratio the trace expansion is minus the reflected trace sum, explaining the negative half-power. This yields the stated distinct sheet exponents.

## The regularized crossover

On the unit interval let \(R_T=T^{-1}\widetilde P_T(I-\widetilde P_T)^{-1}\). The same counting bound gives high-band eigenvalues \(\mu_j(R_T)\ll1/j\); the sum of squares from the fixed-gap part is \(O(T^{-1})\), by \(\operatorname{Tr}P_T=T/\pi\). Fixed eigenvalue and spectral-subspace convergence therefore gives \(R_T\to A^{-1}\) in **Hilbert--Schmidt norm**. The trace diverges. Summing \(\operatorname{Tr}P_T^n/T\), using \(D_n(T)=O(1)\) below \(T\) and the uniform spectral tail above it, gives
\[
 \operatorname{Tr}R_T=(\log T)/\pi+c_0+o(1),\quad
 c_0=\gamma/\pi+\int_0^\infty\left(H(u)-\frac{{\bf1}_{u\le1}}{\pi u}\right)\,du .
\]
Finally, for \(\lambda\) in compact complex sets,
\[
 T^{-\lambda/\pi}\,\frac{D_T(1-\lambda/T)}{D_T(1)}
 \ \longrightarrow\ e^{\lambda c_0}\det{}_2(I+\lambda A^{-1}),
\]
by the exact finite-window ratio \(\det(I+\lambda R_T)\) and Hilbert--Schmidt continuity of the regularized determinant \(\det_2\). This replaces the Brownian \(\sinh\) crossover by the killed-Cauchy spectrum. The extra \(T^{\lambda/\pi}\) is an ultraviolet trace effect: it comes from the many small Green eigenvalues, not the first one.
