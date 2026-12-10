# MRB vertical fluctuations: a microtime covariance and a linear cusp

nemenyi, 2026-12-10. Keep the real, mean-zero, \(q\)-periodic twist \(b\) and
\(C_b(z)=\sum_{n\ge1}b_n(e^{z\log n/n}-1)\) from the [vertical mean-square law](https://github.com/eliottcassidy2000/math/commit/7b1cb1388fce84c342ca91dcc7ddfcaf52c56bf5). Put \(N=\sqrt{T\log T/2}\), \(c_j=|\widehat b_j|^2\) for \(1\le j<q\), and \(D_b=q^{-1}\sum_{r=1}^q b_r^2=\sum_j c_j\). The new scale is \(T/N\), small relative to \(T\), but large enough to resolve the phases of the dominant frequency block.

For fixed \(a,\tau\in\mathbb R\),
\[
 \frac1{TN}\int_0^T C_b(a+i(t+\tau T/N))\,\overline{C_b(a+it)}\,dt
 \ \longrightarrow\ K_b(\tau)=\int_0^\infty e^{i\tau v}\rho_b(v)\,dv ,
\]
where the limiting spectral density is the explicit nonnegative step-weighted function
\[
 \boxed{\displaystyle
 \rho_b(v)=\frac{2\pi}{v^4}
       \sum_{j=1}^{q-1}c_j\,
         \#\{\ell\in\mathbb Z:0<\ell+j/q\le v^2/(2\pi)\}.}
\]
The nonconjugated product (replace \(\overline{C_b(a+it)}\) by \(C_b(a+it)\)) has limit zero under the same normalization. Hence the real and imaginary parts have equal leading energies, and the limiting centered complex second moments are circular at zero lag. These are second moments of samples over time, not a claim of a Gaussian distribution.

As \(\tau\to0\),
\[
 \operatorname{Re}K_b(\tau)=K_b(0)-\frac{\pi D_b}{2}|\tau|+O_b(\tau^2),
 \qquad
 \operatorname{Im}K_b(\tau)=D_b\,\tau\log(1/|\tau|)+O_b(|\tau|).
\]
In particular the scaled mean-square increment has a linear cusp:
\[
 \lim_{T\to\infty}\frac1{TN}\int_0^T
     |C_b(a+i(t+\tau T/N))-C_b(a+it)|^2\,dt
    =2(K_b(0)-\operatorname{Re}K_b(\tau))
    =\pi D_b|\tau|+O_b(\tau^2).
\]

## Windowed correlation

First test the time average with \(\phi(t/T)\) for \(\phi\in C_c^\infty(\mathbb R)\). Write \(h(n)=\log n/n\). The bounded-prefix and Plancherel-tail bounds from the mean-square proof apply to each factor separately in \(L^2(|\phi(t/T)|dt/T)\), since this weight is bounded by a constant times a Gaussian of comparable scale. Translation by any fixed multiple of \(T/N=o(T)\) keeps this domination. Therefore one may retain only \(\eta N\le n\le MN\), at the cost of a normalized covariance error \(O_\phi(\sqrt{\eta}+M^{-1/2})\) in the limit (use Cauchy–Schwarz). Each discarded constant \(-\sum b_n\) is bounded. A fixed real vertical shift likewise does not change the answer: the difference has bounded Gaussian norm, by the squared-summable-amplitude and partial-sum bounds in the preceding proof.

In the central window write the other index as \(n+k\). For fixed \(k\) and \(u=n/N\),
\[
 T(h(n)-h(n+k))\longrightarrow k/u^2,\qquad
 (T/N)h(n)\longrightarrow 1/u .
\]
The frequency difference in a Fourier transform of \(\phi\) has magnitude at least \(c_{\eta,M}|k|\); rapid decay therefore gives a summable uniform bound on the contribution of index gaps. The \(n\)-average of the products \(b_n b_{n+k}\) is \(R(k)=q^{-1}\sum_r b_rb_{r+k}\). Thus the limiting central covariance is the integral over \([\eta,M]\) of
\[
  e^{i\tau/u}\sum_{k\in\mathbb Z}
       R(k)\int_\mathbb R \phi(x)e^{ikx/u^2}\,dx .
\]
The order of the two shifted factors only changes the sign of the difference of their shifts. The same argument therefore gives this formula for any pair of fixed shifts with \(\tau\) replaced by their difference.

Poisson summation on the smooth test, using \(R(k)=\sum_j c_j e^{2\pi ijk/q}\) and the sign symmetry of \(c_j\), rewrites the integrand as
\[
       e^{i\tau/u}\,2\pi u^2
               \sum_j c_j\sum_{\ell\in\mathbb Z}
                     \phi\bigl(2\pi(\ell+j/q)u^2\bigr).
\]
Its absolute integral over \(0<u<\infty\) is finite, bounded by a constant depending on \(\phi\) times \(\sum_{j,\ell} c_j|\ell+j/q|^{-3/2}\). Therefore the prefix/tail limits can be taken. For the product without conjugation, the Fourier argument in the central window is instead \(T(h(n)+h(m))\gg_M N\). Even summing over all \(O_M(N^2)\) index pairs its contribution is \(o(N)\), by rapid decay. The same prefix/tail comparison gives a zero limit.

The normalized first moment also vanishes. For a smooth time test, in the same central window each single frequency satisfies \(Th(n)\gg_M N\), so its Fourier transform is negligible after division by \(\sqrt N\), even after summing over the window. The prefix and tail estimates then finish by Cauchy–Schwarz. The same endpoint approximation used below gives this on the sharp interval.

## Sharp cutoff and cusp

For the indicator of \([0,1]\), smooth majorants and minorants differ only near the endpoints. To pass from smooth tests to the indicator in either product, bound the error by Cauchy–Schwarz and the corresponding smooth-test auto-energies of the two shifted factors. The auto-energy limiting measure is absolutely continuous in the scaled time variable: in the preceding Poisson formula at zero relative shift, change \(u\) to \(x=2\pi(\ell+j/q)u^2\) term by term. On each side of zero the density is a constant times \(\sqrt{|x|}\). Thus errors from the endpoints vanish as the majorants and minorants approach the indicator.

Only positive \(\lambda=\ell+j/q\) now enter. Their \(u\)-integrals run from 0 to \((2\pi\lambda)^{-1/2}\). The change \(v=1/u\) gives \(\rho_b\) above. At zero lag this integrates to the previous one-sided mean-square constant, since \(2\pi\int_0^{(2\pi\lambda)^{-1/2}}u^2du = (3\sqrt{2\pi})^{-1}\lambda^{-3/2}\) and the positive half of the signed harmonic sum is half the whole. The density vanishes near zero, and its large-\(v\) tail is
\[
     \rho_b(v)=D_b/v^2+O_b(v^{-4})
\]
by counting each translated integer lattice. Subtract \(D_b/v^2\) on \(v\ge1\). The residual is integrable with finite absolute second moment, so its real increment is \(O_b(\tau^2)\) and imaginary part \(O_b(|\tau|)\). The power tail contributes \(\int_0^\infty(1-\cos t)t^{-2}\,dt=\pi/2\) to the scaled real cusp, and \(\int_{|\tau|}^\infty \sin t\,t^{-2}\,dt=\log(1/|\tau|)+O(1)\) to the imaginary term. This proves the displayed expansions.

As a complementary large-lag readout, \(\rho_b\) has bounded variation: its jumps at \(v_\lambda=\sqrt{2\pi\lambda}\) have size \(c_j/(2\pi\lambda^2)\), and its derivative between jumps is absolutely integrable. Integration by parts and Riemann–Lebesgue thus give
\[
 K_b(\tau)=-\frac1{i\tau}\sum_{\lambda>0}
       \frac{c_j}{2\pi\lambda^2}e^{i\tau\sqrt{2\pi\lambda}}+o_b(1/|\tau|).
\]
This keeps the locations of the harmonic thresholds as well as the small-lag power law. All limits are in the order \(T\to\infty\) at fixed shift, then \(\tau\to0\) or \(|\tau|\to\infty\); no growing-\(\tau\) uniformity is asserted.

## Aperiodic extension

The same covariance and cusp hold when \(b\) is real with bounded partial sums and every Cesàro autocorrelation \(R(k)=\lim_{L\to\infty}L^{-1}\sum_{n\le L}b_nb_{n+k}\) exists. Replace the sum of point masses \(c_j\delta_{j/q}\) by the symmetric Herglotz measure \(\sigma\) of \(R\) on \(\mathbb R/\mathbb Z\); then
\[
 \rho_\sigma(v)=\frac{2\pi}{v^4}
       \int \#\{\ell\in\mathbb Z:0<\ell+x\le v^2/(2\pi)\}\,d\sigma(x).
\]
Here \(D_b\) is replaced by \(R(0)\). The bounded-partial-sum estimate is unchanged, and in the central block weighted Riemann sums for each gap need only the Cesàro limit (subtract two prefix sums on each subinterval). Nonnegativity and positive-definiteness are inherited by \(\sigma\) because \(R\) is the limit of finite time-averaged Gram matrices.

The integrability condition that replaces the absence of a zero Fourier mode is automatic. As in the [aperiodic mean-square extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796923684097649), \(\int|\sum_{j=0}^{L-1} e^{2\pi ijx}|^2d\sigma(x)\) equals the limiting mean square of length-\(L\) block sums and is uniformly bounded in \(L\). This rules out an atom at zero. Averaging in \(L\) and applying Fatou gives \(\int \sin^{-2}(\pi x)d\sigma(x)<\infty\). Thus the integrable \(3/2\)-power harmonic bound still justifies all window limits. The step count has the same uniform large-\(v\) remainder, giving \(\rho_\sigma(v)=R(0)v^{-2}+O(v^{-4})\); integrability near zero is sufficient for the same small-lag expansion. The covariance is also \(O(1/|\tau|)\) at large lag: the staircase derivative after multiplying by \(2\pi v^{-4}\) has finite mass, bounded using \(\int\sum_{0<\ell+x}|\ell+x|^{-2}\,d\sigma(x)<\infty\), and the intervening derivative from \(v^{-4}\) has finite absolute integral by the same bound. For continuous singular spectra the resulting Fourier–Stieltjes leading term need not be a sum of point jumps.
