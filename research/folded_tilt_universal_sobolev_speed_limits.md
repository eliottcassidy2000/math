# Universal speed limits for changing folded tilts

Let \(A_r(s)\) be the best possible mean-zero \(H^s\to L^2\) operator norm after \(r\) folded tilts, allowing the schedule to depend on \(r\). The improvement of [random tilts at small Sobolev exponent](https://github.com/eliottcassidy2000/math/blob/fe4718804fd959b6d0466ca1e4bc0ecd90c7ea88/05-knowledge/results/folded-tilt-iid-sharp-exponential-sobolev-mixing.md) is as large as possible to first order as \(s\downarrow0\), even against arbitrary deterministic schedules chosen with full knowledge of the horizon.

Write \(\Gamma(s)=\limsup_{r\to\infty}-r^{-1}\log A_r(s)\). Two schedule-independent bounds are
\[
\Gamma(s)\le
\min\left\{(s+\tfrac12)\log 2,\ 
\inf_{Q\in\mathbb Z,\ Q\ge3}\bigl[s\log Q-\log\cos(\pi/Q)\bigr]\right\}.
\]

## A simultaneous frequency cannot be killed

Given \(r\) arbitrary tilts \(t_1,\ldots,t_r\), put \(Q^r+1\) points \(j(t_1,\ldots,t_r)\bmod1\), \(0\le j\le Q^r\), into the \(Q^r\) equal boxes of the torus. Subtract two in one box. The resulting nonzero frequency \(m\le Q^r\) has \(\|m t_i\|_{\mathbb R/\mathbb Z}\le1/Q\) for all \(i\), so the absolute multiplier is at least \(\cos(\pi/Q)^r\). Its normalized contribution is at least \((1+Q^{2r})^{-s/2}\cos(\pi/Q)^r\). This works even for a horizon-dependent choice of all the tilts.

With \(Q\) nearest to \(\pi/\sqrt s\) the bound is \(\frac{s}{2}\log(1/s)+(\log\pi+\frac12)s+o(s)\). In the iid uniform result, the integral of \(|\cos \pi x|^{1/s}\) is asymptotic to \(\sqrt{2s/\pi}\) by the two endpoint Gaussian expansions. Thus its exponent is \(\frac{s}{2}\log(1/s)+\frac{s}{2}\log(\pi/2)+o(s)\), and
\[
\Gamma(s)\sim \tfrac{s}{2}\log(1/s)\qquad(s\downarrow0).
\]

## An atomic law cannot spread all shallow frequencies thinly enough

The unfolded combined shift measure \(\mu\) has at most \(N=2^r\) atoms. The Fejér kernel of order \(M=2N-1\) is nonnegative and equals \(2N\) at zero. Its double integral against \(\mu\) is therefore at least \(2N\sum_x\mu(x)^2\ge2\). Expanding it into characters and removing the constant term gives
\[
2\sum_{j=1}^M(1-j/(M+1))|\widehat\mu(j)|^2\ge1.
\]
Some \(1\le j\le M\) has multiplier at least \(1/(2\sqrt N)\) in absolute value. This yields the other upper bound. The [dyadic exact cutoff](https://github.com/eliottcassidy2000/math/blob/3c6fa969c352898cf59287934c39792143c2db46/research/folded_tilt_dyadic_schedule_optimal_exact_spectral_cutoff.md) gives exponent \(s\log2\), so \(\Gamma(s)=s\log2+O(1)\) as \(s\to\infty\). These envelope bounds do not assert a globally optimal schedule for fixed intermediate \(s\).

## Cosine-shaped packing improves the small-\(s\) constant

Write \(Z(s)=\int_{-1/2}^{1/2}\cos(\pi x)^{1/s}\,dx\) and \(\gamma_{\rm iid}(s)=-s\log Z(s)\). One has the all-\(s>0\) bound
\[
\gamma_{\rm iid}(s)\ \le\ \Gamma(s)\ \le\ \gamma_{\rm iid}(s)+s\log2.
\]
The upper bound needs no coordinate grid and puts the iid schedule within a factor \(2^s\) **per step** of the best possible exponential norm base.

For \(t_1,\ldots,t_r\) use the covolume-one lattice of \((j,jt_1+m_1,\ldots,jt_r+m_r)\), \(j,m_i\in\mathbb Z\). Let \(g(x)=-\log\cos(\pi x)\) on \((-1/2,1/2)\) and take the symmetric convex body consisting of \(|j|\le J\) and \(\sum_i g(x_i)\le r a\). Its volume is \(2J V_r(a)\), where \(V_r(a)\) is the cube volume of the \(g\)-constraint. Minkowski's convex body theorem gives a nonzero lattice vector whenever \(J>2^r/V_r(a)\). The first coordinate cannot be zero: then the others are integers of absolute value less than \(1/2\). Its absolute frequency is thus at most \(J\), and it gives multiplier magnitude at least \(e^{-ra}\).

To price the volume, sample the \(x_i\) independently with density \(e^{-g(x)/s}/Z(s)\), and put \(a_s=\mathbb E g(x)\), which is finite. By the law of large numbers, for every \(\eta>0\) the constraint \(|r^{-1}\sum_i g(x_i)-a_s|\le\eta\) has probability \(1-o(1)\). Changing back to Lebesgue measure gives
\[
 V_r(a_s+\eta)\ \ge\ (1-o(1))Z(s)^r e^{r(a_s-\eta)/s}.
\]
The bound on the worst mode therefore tends to an exponent at most \(a_s+\eta+s\log2-s\log Z(s)-(a_s-\eta)\). Send \(\eta\) to zero. The lower inequality uses the almost-sure iid exponent. This is a convex-body interpolation between the Fourier register and a geometric packing obstruction.