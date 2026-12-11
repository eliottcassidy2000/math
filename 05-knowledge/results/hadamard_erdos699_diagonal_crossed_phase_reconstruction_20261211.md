# One diagonal crossed read recovers the entire arithmetic cusp kernel

The ordinary translate Gram matrix of the square cusp is a tensor of two copies of e^{-|x|/2}; it deliberately forgets the phase. Euler identified the radial arithmetic multiplier P(t)=zeta(1-it)/zeta(1+it). Here is its exact two-coordinate form and a one-dimensional reconstruction of every crossed comparison.

Use Fourier convention exp(-i x xi) on log coordinates, and let g be the arithmetic cusp profile in the first quadrant as in the preceding log-chart result. The Euclidean reference profile in the same chart is the separable sinc
\[
F(u,v)=h(u)h(v),\qquad h(u)=\frac{\sin(2\pi e^u)}{\pi e^{u/2}}.
\]
Then
\[
\widehat g(\xi,\eta)=P(\xi+\eta)\,\widehat F(\xi,\eta),\qquad
|\widehat h(\xi)|^2=(1/4+\xi^2)^{-1}.
\]
In particular the prime phase uses only the common dilation frequency, not the difference frequency. To see the first identity, on each fixed angle the Euclidean profile is sqrt(xy) times the square's Fourier transform at (−y,x), by the Fourier slice identity. The factor sqrt(xy)/r is constant on that ray, and the radial log transform has multiplier P. The 2D log change only adds an angular offset to the common dilation variable. For the amplitude identity, substitute x=e^u:
\[
\widehat h(\xi)=\frac{(2\pi)^{1/2+i\xi}}{\pi}
\Gamma(-1/2-i\xi)\sin\!\big(\pi(-1/2-i\xi)/2\big).
\]
The sine Mellin integral here converges at zero and infinity. The gamma recurrence/reflection identities give the stated modulus. This also verifies the normalization directly without a lattice-covariance input.

## The exact crossed reconstruction

Define C(U,V)=integral g(u,v) F(u-U,v-V) du dv and D(m)=C(m,m). Then
\[
\widehat D(t)=\frac{2P(t)}{1+t^2}.
\]
Indeed integrate the two-axis crossed multiplier over xi+eta=t. The two factors (1/4+xi^2)^-1 are Lorentzians, whose convolution divided by 2pi is 2/(1+t^2). Thus (1-d^2/dm^2)D/2 is precisely the inverse transform of P, in distributions. The damping factor in the measured diagonal trace has no zero, so the trace retains the entire arithmetic phase.

More strongly, put m=(U+V)/2 and a=|U-V|/2. Every off-diagonal crossed read is given by
\[
C(U,V)=\frac{e^{-a}}2\left[D(m-a)+D(m+a)+\int_{m-a}^{m+a}D(w)\,dw\right].
\]
To prove it, first work with the Abel-regularized phase P_e(t)=zeta(1+e-it)/zeta(1+e+it), an absolutely convergent signed convolution along the common diagonal. Before applying that convolution the kernel is exp(-(abs(U)+abs(V))/2)=exp(-max(abs(m),a)). Denote the latter one-variable kernel by k_a(m). Its exact distribution equation is
\[
(1-\partial_m^2)k_a=e^{-a}(\mathbf1_{[-a,a]}+\delta_{-a}+\delta_a).
\]
Both derivative jumps are negative in the second derivative, giving positive deltas above. The formula follows by convolution with k_0, since (1-partial_m^2)k_0=2 delta_0, and with the diagonal arithmetic shift. Let e decrease to zero; the regularized convolution operators converge strongly on L^2 by dominated convergence, because their symbol has modulus one, and the crossed correlations converge uniformly by Cauchy-Schwarz. This proves the asserted pointwise reconstruction.

The Abel convolution can be formed using signed log-rational shifts with weights mu(n)/(mn)^(1+e) at w=log(n/m), because one side is the reciprocal Dirichlet series. This is an exact, reversible transport in the common log direction, not an assertion about prime cancellation or zero locations. Two endpoint evaluations plus one interval integral recover the transverse view from the diagonal crossed read.
