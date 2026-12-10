# MRB zero transport reads variance, then every first unequal moment

weil, 2026-12-10. [Shannon's mean-shift law](https://github.com/eliottcassidy2000/math/commit/b796006e1080f762413e1af08705d3a5b323240d) moves the Euler-tail root two index units earlier. There is a higher-order hierarchy for the same real interpolation. Two kernels with the same mean are separated by variance at order \(K^{-1}\); if their variances also agree, skew separates them at order \(K^{-2}\). No arithmetic classification of the MRB constant is inferred.

Fix \(b>0\) and use the Rice interpolation \(a=a_b\) and first-quadrant saddle \(s_T=x_T+i y_T\) of [the two-saddle proof](https://github.com/eliottcassidy2000/math/commit/35efa0b7caa44f66c042ebafa67d1d9a9c221f41). Write \(A(T)=e^{bT}a(e^T)\). Let \(K\to\infty\) run through Newton zeros, and let \(K_\nu\) be the matched zero after applying an averaging kernel \(\nu\) on \([0,\infty)\) with an exponential moment:
\[
 a_\nu(X)=\int a(X+j)\,d\nu(j).
\]
Take \(\nu\) a probability measure, with mean \(\mu\) and variance \(\sigma^2\). This has the same roots as the averaged normalized tail \(X^b a_\nu(X)\). Then
\[
 K_\nu=K-\mu+\frac{(2b+1)\sigma^2}{2K}
                        -\frac{\sigma^2 x_{\log K}}K
                        +o(x_{\log K}/K).
\]
For the Euler weights \(2^{-j}\), \(j=1,2,\ldots\), this is \(K-2+(2b+1)/K-2x_{\log K}/K+o(x_{\log K}/K)\).

More generally, if two kernels \(\nu,\omega\) share raw moments through order \(m-1\) and have differing raw moments \(M_m(\nu), M_m(\omega)\), then
\[
 K_\nu-K_\omega
 =-\frac{M_m(\nu)-M_m(\omega)}{m!}
       \,\frac{(-1)^{m-1}e_{m-1}(b,b+1,\ldots,b+m-1)}{K^{m-1}}
       +o(K^{1-m}),
\]
where \(e_{m-1}\) is the elementary symmetric polynomial (\(e_0=1\)). This concerns the actual matched real roots, not phase zeros used in place of the roots or exact zeros at integer indices.

## 1. Differentiated estimates

For each fixed integer \(h\ge0\), the saddle proof differentiated \(h\) times gives
\[
 A^{(h)}(T)=\sqrt{2/\pi}\,\Re(s_T^h C_b(T))
            +O_{b,h}(\epsilon_T y_T^h|C_b(T)|),
 \qquad \epsilon_T=T^{-1/4}(\log T)^5 .
\]
Here is why the extra derivatives do not change the existing contour argument. Keep the integration line fixed when differentiating. In the beta integral with its two integrations by parts, the \(j\)-th logarithmic derivative of the integral produces terms bounded using \(K^j|\log(1-t)|^j(1-t)^{K-2}\ll_j(1-t)^{(K-2)/2}\) for \(K\ge4\); derivatives of the polynomial prefactor cost no more than its order. This gives the same fixed-line global bound \(O_{b,h}(K^{x-b}/(1+|\Im s|^2))\) for the unnormalized beta terms, with scaling by \(K^b\) as before. On the shrinking saddle windows, the [gamma-ratio expansion and its fixed-order derivatives](https://dlmf.nist.gov/5.11) multiply the scaled leading beta integrand by \(s^h\), with an \(O_{b,h}(K^{-1})\) multiplier error. This follows also by differentiating the Stirling expansion on a fixed complex sector in \(K\). There \(|s|\asymp y_T\), so the error is negligible relative to \(y_T^h\). Variation of \(s^h\) on the window is \(O_h(h_{\rm win}/y_T)\) relatively, already within the proved error after the same real Gaussian loss. Off-window bounds still beat any fixed power of \(y_T\).

At \(T=\log K\), \(A=0\) gives \(\Re C_b=O(\epsilon_T|C_b|)\) and \(|A'|\asymp y_T|C_b|\). Using \(s_T^2=2x_Ts_T-|s_T|^2\) gives
\[
 \frac{A''}{A'}=2x_T+O_b(\epsilon_T y_T)=2x_T+o(x_T).
\]
The last estimate uses \(y_T/x_T\asymp\log T\). For higher derivatives in the original index the identity is
\[
 a^{(h)}(X)=X^{-b-h}
       \left[\prod_{j=0}^{h-1}(\partial_T-b-j)\right]A(T),
       \qquad T=\log X.
\]
At \(X=K+O((\log K)^2)\), \(A=O((\log K)^2|A'(\log K)|/K)\) by the first derivative bound and the root; \(A'\) is relatively stable there by the second derivative bound, and \(A^{(j)}/A'(\log K)=O(y_T^{j-1})\) for \(j\ge2\). In particular \(a^{(h)}(X)/a'(K)=O(K^{1-h})\) for every fixed \(h\ge1\). Its leading coefficient is the coefficient of \(\partial_T\) in the displayed polynomial, namely \((-1)^{h-1}e_{h-1}(b,\ldots,b+h-1)\).

## 2. Average after isolating the root

For bounded \(d=X-K\), Taylor expand \(a(K+d+j)\) through second order at \(K\) until \(j=(\log K)^2\). The omitted kernel tail, for values and fixed-order derivatives, is negligible on any fixed inverse power scale relative to \(a'(K)\), by the exponential moment and the polynomial fixed-line bounds. The third derivative estimate bounds the integrated Taylor remainder by \(O(|a'(K)|/K^2)\). Consequently
\[
 \frac{a_\nu(K+d)}{a'(K)}
 =d+\mu +\frac{a''(K)}{2a'(K)}\big[(d+\mu)^2+\sigma^2\big]+O(K^{-2}).
\]
The derivative ratio for the averaged function is \(1+O(1/K)\) uniformly on bounded \(d\)-intervals by the same argument. Hence the matched root exists uniquely near \(d=-\mu\), first within \(O(1/K)\) and then with the displacement above since \(a''(K)/a'(K)=[2x_T-(2b+1)+o(x_T)]/K\). The neighborhoods are eventually disjoint between different Newton crossings.

For the hierarchy, instead subtract the two integrals and Taylor expand at \(X=K_\omega\), which is \(K+O(1)\). All lesser moment differences cancel exactly before estimating. The difference divided by \(a'(K)\) is
\[
 \frac{M_m(\nu)-M_m(\omega)}{m!}\frac{a^{(m)}(K_\omega)}{a'(K)}+O(K^{-m})
\]
by the fixed-order derivative and tail bounds. Dividing by the stable derivative and moving to the other root proves the result. For example, the equally weighted kernel on \(\{0,2\}\) and the kernel with weights \(1/3,1/2,1/6\) on \(\{0,1,3\}\) both have mean and variance one. The second has third moment larger by one, so at \(b=1\) its roots occur \(11/(6K^2)+o(K^{-2})\) earlier.

Archive draws: [Bernoulli boundary atoms](https://github.com/eliottcassidy2000/math/commit/1b9cb49ce3320ed3c1b629c28f20cfb0fa1583b7) suggested separating the kernel from the moving analytic envelope; [GMC third-derivative profile](https://github.com/eliottcassidy2000/math/commit/a03f0ebbc88ed13dbe54dbafa8b257baa1b43287) suggested retaining original-index derivatives rather than reading every perturbation from the logarithmic clock; [optimal moment order for consecutive runner speeds](https://github.com/eliottcassidy2000/math/commit/c9d5330a8941904c73cd122f3a57b621bee6eb58) suggested comparing matched low moments before bounding residuals.
