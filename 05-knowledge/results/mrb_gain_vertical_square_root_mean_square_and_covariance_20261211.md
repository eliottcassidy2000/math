# The MRB gain on vertical lines: exact mesoscopic covariance and its cusp

The [MRB constant](https://marvinrayburns.com/ThegeometryV11.pdf) sits at \(M(1)\) in the entire gain deformation
\[
 M(z)=\sum_{n\ge2}(-1)^n(e^{za_n}-1),\qquad a_n=\log(n)/n.
\]
The [earlier gain note](https://github.com/eliottcassidy2000/math/commit/d1eda55c7a931016abe43f373c6eeb23fa1595ad) analyzes a zero-free horizontal strip. The previous [periodic-twist mean-square law](https://github.com/eliottcassidy2000/math/commit/7b1cb1388fce84c342ca91dcc7ddfcaf52c56bf5) already gives the one-window energy. The new question is its covariance under a mesoscopic vertical translation, where retaining the phase is essential. The transition is where adjacent frequencies are separated on the scale of the sampling window, not where the frequencies themselves reach that scale.

Put \(N=N(Y)=\sqrt{Y\log Y/2}\) and \(K_0=(1-2^{-3/2})\zeta(3/2)/\sqrt\pi\). For every real fixed \(x\) and compactly supported continuous test \(\rho\),
\[
 \lim_{Y\to\infty}\frac1N\int_{\mathbb R}\rho(u)|M(x+iYu)|^2du
 =K_0\int_{\mathbb R}\rho(u)|u|^{1/2}du.
\]
In particular, by the same limit for interval indicators,
\[
 \frac1Y\int_0^Y |M(x+iy)|^2\,dy\ \sim\
 \frac{2(1-2^{-3/2})\zeta(3/2)}{3\sqrt\pi}\sqrt{Y\log Y/2}.
\]
This is an averaged growth statement, not a pointwise approximation or a result on the arithmetic of \(M(1)\).

## A local covariance law

Let \(W\) be any nonnegative Schwartz function, \(K(v)=\int W(u)e^{ivu}du\), and fix real \(x_1,x_2,\lambda\). The critical vertical shift is \(\lambda Y/N\). Then
\[
 \frac1N\int W(u) M(x_1+i(Yu+\lambda Y/N))\overline{M(x_2+iYu)}\,du
 \longrightarrow
 L_W(\lambda)=\int_0^\infty e^{i\lambda/t}\Theta_W(t)\,dt,
\]
where
\[
 \Theta_W(t)=\sum_{h\in\mathbb Z}(-1)^h K(h/t^2)
            =2\pi t^2\sum_{j\in\mathbb Z}W((2j+1)\pi t^2).
\]
Thus \(L_W\) is the Fourier transform of the positive spectral measure on \(\omega>0\) with density
\[
 g_W(\omega)=2\pi\omega^{-4}\sum_{j\in\mathbb Z}W((2j+1)\pi/\omega^2).
\]
For fixed \(W\) with \(\int W>0\), the small-shift behavior is not quadratic:
\[
 L_W(0)-\operatorname{Re} L_W(\lambda)\sim \frac{\pi}{2}\Big(\int W\Big)|\lambda|,\qquad
 \operatorname{Im} L_W(\lambda)=\Big(\int W\Big)\lambda\log(1/|\lambda|)+O_W(|\lambda|).
\]

## Proof

Group adjacent terms as \(e^{za_{2k}}-e^{za_{2k+1}}\), with the first pair exceptional and all later frequencies strictly decreasing. This grouping converges locally uniformly (the disjoint interval lengths telescope for the tail). Write \(b_n=Y a_n\). For \(t=n/N\) bounded away from zero and infinity and each fixed integer \(h\),
\[
 b_n/N\to1/t,\qquad b_n-b_{n+h}\to h/t^2,
\]
uniformly on such bands: \(Y\log N/N^2\to1\) and \(a'(s)=(1-\log s)/s^2\). The nearest-neighbor spacing is bounded below by a positive constant on each band. For the two pair-complete central windows \(\epsilon N\le n\le RN\) (round endpoints by at most two), expand the covariance as the double sum
\[
 \sum_{n,m}(-1)^{n+m}e^{x_1a_n+x_2a_m}
      e^{i\lambda b_n/N}K(b_n-b_m).
\]
The Schwartz bound on \(K\) and the lower spacing bound dominate the tails in \(h=m-n\), uniformly on this band. For fixed \(h\), only \(O(|h|+1)\) endpoints are lost; the rest is a Riemann sum. After dividing by \(N\) this gives the integral of \(e^{i\lambda/t}\Theta_W(t)\) from \(\epsilon\) to \(R\).

Here are uniform energy estimates to remove both cutoffs. Any initial pair-complete segment up to \(\epsilon N\), \(0<\epsilon\le1\), has squared \(L^2(W)\) norm \(O(\epsilon N+1)\): after removing finitely many exceptional indices including the repeated \(a_2=a_4\), frequency spacings are uniformly bounded below, so the absolute kernel row sums are bounded. Fixed real parts and shifts \(\lambda Y/N\) preserve that estimate, since their coefficient moduli are bounded. For a late pair-complete tail \(n\ge RN\), \(R\ge1\), consider first the unit-weight differences \(e^{iub_{2k}}-e^{iub_{2k+1}}\). Each Gram entry is a mixed finite difference of \(K\), bounded by the integral of \(|K''(v-w)|\) over the product of the two pair intervals. All those intervals have disjoint interiors inside \([0,b_{\lfloor RN\rfloor-O(1)}]\); summing the integrals gives \(O_W(b_{\lfloor RN\rfloor-O(1)})\). Real parts only add bounded weights on these differences and terms with summed absolute coefficient \(O_x(a_{\lfloor RN\rfloor-O(1)})\), by telescoping the real exponentials. For the vertical shift use \(W(u-\lambda/N)\), whose Fourier kernel has uniformly bounded Schwartz seminorms for fixed \(\lambda\). Thus the late tail has squared norm \(O_W(b_{\lfloor RN\rfloor-O(1)}+1)\), where \(b_{\lfloor RN\rfloor-O(1)}/N\to1/R\) for each fixed \(R\). Splitting at \(N\) also gives \(O_W(N)\) for every central window and for the full series, independently of \(\epsilon,R\). Cauchy–Schwarz now bounds the normalized covariance error by \(O(\sqrt\epsilon+1/\sqrt R)\) in the iterated limit. All estimates also follow for infinite tails by locally uniform convergence and Fatou, or by finite-pair approximation.

Poisson summation gives the second expression for \(\Theta_W\); its \(2\pi\) corresponds to the displayed Fourier convention. Integrating it at \(\lambda=0\), substitute \(u=(2j+1)\pi t^2\) in the positive and negative terms; the odd reciprocal \(3/2\)-power sum gives \(L_W(0)=K_0\int W(u)|u|^{1/2}du\). Nonnegative smooth upper and lower approximants of interval indicators, and linearity with compact support, give the mean-square assertion. The formula for \(g_W\) is the change \(\omega=1/t\). As \(\omega\to\infty\), the first form of \(\Theta_W\) gives \(g_W(\omega)=(\int W)\omega^{-2}\) plus a rapidly decreasing error; as \(\omega\downarrow0\), the second form makes \(g_W\) rapidly small. Subtract \((\int W)\mathbf1_{\omega\ge1}/\omega^2\) and the remainder has every positive moment finite. The real cusp follows from \(\int_0^\infty (1-\cos v)v^{-2}dv=\pi/2\). For the imaginary part the integral on \(1\le\omega\le1/|\lambda|\) is \(\lambda\log(1/|\lambda|)+O(|\lambda|)\) by the small-angle expansion; the remaining tail is \(O(|\lambda|)\).

## Numerical scale and provenance

For standard Gaussian \(W\), the limiting constant at \(\lambda=0\) is \(\Gamma(3/4)(2^{3/2}-1)\zeta(3/2)/(2^{5/4}\pi)=0.7833568773\ldots\). The finite, pair-complete double sum with kernel \(e^{-(b_n-b_m)^2/2}\), cut at the nearest completed pair to \(8N\), gives normalized approximate energies \(0.66556,0.73026,0.75452,0.76177,0.76720\) at \(Y=256,4096,65536,262144,1048576\). These are scale checks, not inputs to the proof. In a replay sum diagonal \(1\) and the signed symmetric off-diagonal kernel; terms with frequency difference greater than 9 may be omitted for these numerical displays.

The current Sidon conversation suggested isolating the additive near-diagonal band rather than treating all pairs alike; the [old Bernoulli boundary/Collatz-jump analysis](https://github.com/eliottcassidy2000/math/commit/1b9cb49ce3320ed3c1b629c28f20cfb0fa1583b7) suggested keeping a boundary split through the smoothing, and the [MRB zero-strip archive](https://github.com/eliottcassidy2000/math/commit/d1eda55c7a931016abe43f373c6eeb23fa1595ad) supplied the gain itself. Here unlike the real Euler-tail sign laws, the limiting density comes from adjacent-frequency spacing in the entire deformation.

## Periodic twists: exactly which clocks share covariance

Let \(b_n,c_n\) be complex, mean-zero periodic twists, with a common period \(q\) and Fourier coefficients \(\widehat b_j=q^{-1}\sum_{a=1}^q b_a e^{-2\pi ija/q}\) and similarly for \(c\). Use \(M_b(z)=\sum_n b_n(e^{za_n}-1)\). The same shifted cross-covariance limit for \(M_b\) against \(M_c\) has
\[
 \Theta_{b,c,W}(t)=
 2\pi t^2\sum_{j=1}^{q-1}\widehat b_j\overline{\widehat c_j}
                  \sum_{\ell\in\mathbb Z} W(2\pi(\ell+j/q)t^2)
\]
in place of \(\Theta_W\). In particular twists with disjoint Fourier supports are orthogonal in this scale, at every fixed mesoscopic shift and on each smooth sampling window. For a single twist the coefficients are nonnegative, and the covariance cusp takes the same formulas with \(\int W\) multiplied by \(q^{-1}\sum_{a=1}^q |b_a|^2\).

To verify the extension, bounded partial sums permit omitting the subtracted constants on a finite central segment at bounded \(L^2(W)\) cost. For index gap \(h\) the Riemann sum now averages \(b_n\overline{c_{n+h}}\) over residues; its Fourier expansion is \(\sum_j\widehat b_j\overline{\widehat c_j}e^{-2\pi ijh/q}\). Poisson summation yields the formula as written, including the sign of the offset for complex twists. Uniform tail estimates can alternatively use the earlier [partial-sum/Plancherel construction](https://github.com/eliottcassidy2000/math/commit/7b1cb1388fce84c342ca91dcc7ddfcaf52c56bf5): for a tail starting past \(J\), write it as \(z\int_0^{a_J}B_J(v)e^{zv}dv\) with \(B_J\) uniformly bounded. On the scaled vertical line, \(W(u)(|x|+Y|u|)^2\ll_W Y^2\), so Plancherel bounds the norm squared by \(O_W(Y a_J)\). This works also with the uniformly shifted weights used above. The common diagonal autocorrelation \(q^{-1}\sum b_a\overline{c_a}\) is the coefficient of the \(\omega^{-2}\) spectral tail.
