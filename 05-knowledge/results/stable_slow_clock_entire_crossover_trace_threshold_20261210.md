# Slow clocks: entire crossover and the changed marginal trace coefficient

The [slow-clock Fourier calibration](stable_slow_clock_finite_part_universal_matching_20261210.md) compares determinants after subtracting their moving bulk on \(\Re\lambda>0\). A different calibration extends across the negative axis, where the determinant zeros live: use an explicit finite polynomial of free-trace counterterms. The resulting entire function has the same limiting zeros as in the pure stable model. A borderline trace in the mixture, however, has a genuinely different coefficient of \(\log T\).

Let
\[
 \psi(y)=\int_0^\delta u^{\beta-1}|y|^{\alpha+u}\,du,\quad
 \beta,\delta>0,\quad 0<\alpha<\alpha+\delta\le2,\quad
 N=1/\psi(1/T).
\]
Let \(p_n(0)=(2\pi)^{-1}\int e^{-n\psi(y)}dy\) be the free return density. As before \(P_T\) is the finite-window convolution and \(D_T(w)=\det(I-wP_T)\). On the rescaled interval put \(R_T=N^{-1}\widetilde P_T(I-\widetilde P_T)^{-1}\), and let \(A\) be the unit-interval killed stable generator of index \(\alpha\). Write \(r=1+\lfloor1/\alpha\rfloor\).

## Exact finite counterterms and entire limit

For \(m<1/\alpha\), use the exact full free trace
\[
 L_m(T)=\frac{T}{N^m}\sum_{n\ge m}\binom{n-1}{m-1}p_n(0).
\]
At the borderline integer \(m=1/\alpha\), take the same sum only to \(n\le N\). Then
\[
 \exp\left[-\sum_{m<r}\frac{(-1)^{m+1}}{m}\lambda^m L_m(T)\right]
 \frac{D_T(1-\lambda/N)}{D_T(1)}
 \ \longrightarrow\
 \det_r(I+\lambda A^{-1})\,
 \exp\left[\sum_{m<r}\frac{(-1)^{m+1}}{m}\lambda^m \kappa_m^*\right]
\]
locally uniformly on the entire complex plane. The constants \(\kappa_m^*\) use only the stable heat trace \(H(u)=\operatorname{Tr}e^{-uA}\) and \(c=\Gamma(1+1/\alpha)/\pi\):
\[
 \kappa_m^*=
 \begin{cases}
 -\displaystyle\frac{1}{(m-1)!}\int_0^\infty u^{m-1}
       [c u^{-1/\alpha}-H(u)]\,du,& m<1/\alpha,\\[4pt]
 \displaystyle\frac{1}{(m-1)!}\int_0^\infty u^{m-1}
       [H(u)-c u^{-1/\alpha}{\bf1}_{u\le1}]\,du,& m=1/\alpha.
 \end{cases}
\]
The pure stable model with the same *exact cutoff convention* has the identical entire limit. In particular, counts of zeros with multiplicity in every bounded domain whose boundary misses the limiting zeros agree for all large windows, and the zeros tend to the negative killed-generator eigenvalues. This avoids analytic continuation through the cut of the moving bulk logarithm. Replacing the exact counterterms by their leading asymptotics does not generally preserve this statement.

To prove it, on unit scale the forms \(N(I-\widetilde P_T)\) converge in the same min–max compactness argument as the [pure stable window](stable_jump_critical_seam_inversion_schatten_tower_20261210.md), using the multiplier bounds of the [mixture comparison](stable_slow_clock_finite_part_universal_matching_20261210.md). For \(|y|\ge1\), \(\psi(y/T)/\psi(1/T)\ge |y|^\alpha\) so the same Fourier-counting argument gives high-band Green eigenvalues \(O(j^{-\alpha})\); on the fixed-gap part their \(r\)-power sum is \(O(T/N^r)=o(1)\), by \(\operatorname{Tr}P_T=T p_1(0)\). Thus \(R_T\to A^{-1}\) in Schatten \(r\) and the regularized determinant converges locally uniformly.

For the deleted traces use the exact identity
\[
 \operatorname{Tr}R_T^m=N^{-m}\sum_{n\ge m}
   \binom{n-1}{m-1}\operatorname{Tr}P_T^n.
\]
With \(u=n/N\), both \(Tp_n(0)\to c u^{-1/\alpha}\) and \(\operatorname{Tr}P_T^n\to H(u)\). Their difference is uniformly bounded for \(n\le N\), by the mixture's bounded bridge range coefficients. For strict \(m<1/\alpha\) the free bound at infinity is \(Tp_n(0)\ll (n/N)^{-1/(\alpha+\eta)}\) for any \(0<\eta<\delta\) and all sufficiently large \(T\). Indeed in the mixture with weights tilted by \(T^{-u}\) there is a uniformly positive mass of exponents in \([\alpha,\alpha+\eta]\), so the frequency multiplier is bounded below by a constant times \(|y|^{\alpha+\eta}\) on \(|y|\le1\), and by \(|y|^\alpha\) above 1. Choose \(\eta\) small enough that \(m<1/(\alpha+\eta)\). At equality, the tail after the cutoff is the heat trace, with uniform exponential bound for \(n/N\ge1\) by the positive bottom gap and trace convergence at \(n\asymp N\). This proves \(\operatorname{Tr}R_T^m-L_m(T)\to\kappa_m^*\) by Riemann sums. Combine with the defining exponential in \(\det_r\).

## Borderline coefficient

Let \(m=1/\alpha\) be an integer. The trace in this order has the leading growth
\[
 \boxed{\operatorname{Tr}R_T^m
   \sim \frac{c\,\alpha}{(m-1)!\,(1+\beta m)}\log T.}
\]
In the pure case the denominator \(1+\beta m\) is absent. For the proof, define the free scale \(a_n\) by \(n\psi(1/a_n)=1\); Fourier scaling gives \(p_n(0)\sim c/a_n\). The clock obeys \(N(T)\sim T^\alpha(\log T)^\beta/\Gamma(\beta)\) and inversion yields
\[
 a_n^\alpha\sim \frac{\Gamma(\beta)\alpha^\beta n}{(\log n)^\beta}.
\]
Therefore the marginal free sum behaves as a constant times \(\sum_{n\le N}(\log n)^{\beta m}/n\), whose leading term is \((\log N)^{1+\beta m}/(1+\beta m)\). Multiplying by \(T/N^m\) and simplifying gives the boxed coefficient. The geometric discrepancy between the free cutoff and the clipped window remains \(O(1)\); the altered leading coefficient is solely a clock effect. For example the mixed Cauchy threshold \(m=1\) gives \(\operatorname{Tr}R_T\sim\log T/[\pi(1+\beta)]\), despite the same killed Cauchy operator in the limit.
