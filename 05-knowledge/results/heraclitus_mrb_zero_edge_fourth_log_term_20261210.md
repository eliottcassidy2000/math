# The fourth logarithmic term at the MRB random-phase zero edge

For the periodic [MRB random-phase limit](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142), put \(r=v_*\), \(d=\) number of active Fourier residues, \(a=r\sqrt{2\pi/d}\), and \(L=\log(1/\delta)\). The final-strip expected zero intensity has the expansion
\[
 \boxed{\displaystyle
 \log Z(\delta)=-\frac{L^3}{6a^2}
       -\frac{L^2\log L}{4a^2}
       +C L^2-\frac{L(\log L)^2}{8a^2}
       +O(L\log L),}
\]
where \(C\) is the [third coefficient computed by Gauss](https://github.com/eliottcassidy2000/math/commit/3a7889d8f3c962bbc94e98770ceed012dbee7396). The result holds with the uniform time mixture, or conditionally at fixed \(x>0\) using strip width \(\sqrt x\,\delta\). This is an expected intensity for the limiting field, not the probability of finding a zero at any height, and not a statement about the original deterministic deformation.

## Laplace expansion, including the moving cutoff

Use the [tail radii](https://github.com/eliottcassidy2000/math/commit/b95a50f40cd6a5347be129df6898c5d2cff8c48b) \(r_j(v)\), let \(v=r-\delta\), and let \(\varepsilon=\sum_jr_j(v)-1=\kappa\delta+O(\delta^2)\) with \(\kappa=-B'(r)>0\). The following computation is uniform in \(v\) near \(r\). For a fixed direction define the random deficit \(D_v=\sum_j r_j(v)(1-\cos\theta_j)\); the angles are independent and uniform. In the computation write \(a=a(v)=v\sqrt{2\pi/d}\), \(b=3/4\). The ordered saddle formula gives
\[
 \log r_j(v)=-a\sqrt j-b\log j+\gamma_j(v)+O(j^{-1/2}),
\]
where \(\gamma_j(v)\) is periodic in \(j\) of period \(d\); write its mean as \(\bar\gamma(v)\). This follows by ordering the active frequencies, for which \(c_j=(2\pi/d)j+O(1)\).

Let \(\ell=\log t\) and \(\Psi(t)=-\log\mathbb E e^{-tD_v}\). For \(u\ge1\), the one-circle cost is \(\tfrac12\log u+\tfrac12\log(2\pi)+O(1/u)\), by the Gaussian expansion at angle zero; for \(u\le1\) it is \(O(u)\). The analogous tilted mean of \(u(1-\cos\theta)\) is \(1/2+O(1/u)\) above one and \(O(u)\) below; the tilted variance is \(O(1)\) above one and \(O(u^2)\) below. For example these estimates follow by putting \(\theta=y/\sqrt u\) in the defining integrals and bounding the quartic cosine remainder against a Gaussian, with exponentially small contribution from angles bounded away from zero.

Put \(x_0=\ell/a\), and let \(x_*\) solve \(a x_*+2b\log x_*=\ell\). The transition \(t r_j\asymp1\) has \(O(\ell)\) indices around \(j=x_*^2\). Both \(\sum_{tr_j\ge1}(tr_j)^{-1}\) and \(\sum_{tr_j<1}tr_j\) are \(O(\ell)\): group \(\sqrt j\) into unit intervals on either side of \(x_*\); their cardinalities are \(O(1+x_*+\text{distance})\) and the respective summands decay geometrically in that distance. This also bounds the small-argument part of the variance sum.

If one first sums the logarithmic contribution up to \(x_0^2\) without clipping negative terms, the square-root ramp contributes \(\ell^3/(6a^2)\), and the \(b\log j\) sum and periodic constants contribute the \(\ell^2\log\ell\) and \(\ell^2\) terms. The clipping correction matters at the next order. Set \(\eta=2b\log x_0\). In the strip \(x_0-\eta/a\le\sqrt j\le x_0\) the nominal summand \(\ell-a\sqrt j-b\log j\) equals \(a(x_0-\sqrt j)-\eta+O(1)\). The periodic constants move its sign boundary by only \(O(1)\) in the square-root coordinate. Undoing the negative triangle in the half-log sum therefore contributes
\[
 \tfrac12\int_0^{\eta/a}2(x_0-y)(\eta-ay)\,dy
 =\frac{2b^2}{a^2}\ell(\log\ell)^2+O(\ell\log\ell).
\]
The strip has \(O(\ell\log\ell)\) indices, so errors bounded per index are allowable there. Outside the strip the periodic offsets sum to their mean times the count plus \(O(1)\), and the \(O(j^{-1/2})\) errors sum to \(O(\ell)\). Integral comparison for \(\sqrt j\), and Stirling for \(\sum\log j\), now give
\[
 \Psi(e^\ell)=\frac{\ell^3}{6a^2}-\frac{b}{a^2}\ell^2\log\ell
      +C_0\ell^2+\frac{2b^2}{a^2}\ell(\log\ell)^2+O(\ell\log\ell),
 \quad
 C_0=\frac{b\log a+b/2+\bar\gamma(v)/2+\tfrac12\log(2\pi)}{a^2}.
\]

## Matching the optimized Laplace cost

Use \(L_\varepsilon=\log(1/\varepsilon)\) and the approximate log-saddle
\[
 \ell_0=L_\varepsilon+2\log L_\varepsilon-\log(2a^2).
\]
Chernoff gives the upper probability exponent \(-\Psi(e^{\ell_0})+e^{\ell_0}\varepsilon\). For a matching lower bound, tilt by \(e^{-tD_v}\) and choose its mean to be \(\varepsilon(1-K/L_\varepsilon)\) for a fixed sufficiently large \(K\). The one-circle estimates show that \(t\) times the mean is \(\ell^2/(2a^2)+O(\ell\log\ell)\) and \(t^2\) times the variance is \(O(\ell^2)\). The chosen log-tilt therefore differs from \(\ell_0\) by \(O(\log L_\varepsilon/L_\varepsilon)\), by bracketing those two values with a large enough implied constant. Under the tilt, Chebyshev gives fixed positive probability to a window of width \(O(\varepsilon/L_\varepsilon)\) around the mean, entirely below \(\varepsilon\) by a constant times \(\varepsilon/L_\varepsilon\). Undoing the tilt costs only \(O(L_\varepsilon)\) in the log relative to \(-\Psi(t)+t\varepsilon\). Moving the log-tilt back to \(\ell_0\) costs \(O((\log L_\varepsilon)^2)\), since the derivative of \(\Psi(e^\ell)-e^\ell\varepsilon\) on that interval is \(O(L_\varepsilon\log L_\varepsilon)\).

For the upper bound allowing a variable direction, round the direction of the tail to a mesh of spacing \(O(\varepsilon/L_\varepsilon^2)\). The deficit is Lipschitz with bounded constant, so this enlarges the budget only by \(O(\varepsilon/L_\varepsilon^2)\) and costs \(O(L_\varepsilon)\) in log mesh size. The fixed-direction lower window gives real part above 1 by a constant times \(\varepsilon/L_\varepsilon\). The resulting Jensen correction has the same expansion up to \(O(L_\varepsilon\log L_\varepsilon)\).

In the expression \(-\Psi(e^{\ell_0})+e^{\ell_0}\varepsilon\), the coefficient of \(L_\varepsilon(\log L_\varepsilon)^2\) is
\[
 -[2-4b+2b^2]/a^2=-1/(8a^2).
\]
The three preceding terms agree with the shared-ellipsoid expansion; in particular the coefficient of \(L_\varepsilon^2\) is \((1+\log(2a^2))/(2a^2)-C_0\). Replacing \(L_\varepsilon\) by \(L-\log\kappa+O(\delta)\) gives the stated \(C\) without changing the new coefficient, and \(a(v)=a(r)+O(\delta)\) has negligible effect.

Finally use the time mixture restricted to an interval of length comparable to \(\delta/L\) near its endpoint. On that interval the width changes by at most \(O(\delta/L)\), which changes the log estimates by \(O(L)\); the interval itself also costs only \(O(L)\). For the expected zero count use convexity and the secant over the same \(\delta/L\) change of width, as in the third-term proof. All these errors fit inside \(O(L\log L)\).

The [top-form saddle descent](https://github.com/eliottcassidy2000/math/commit/7b256c365b0eb15fdbe0272208aa28d763ee07) suggested optimizing the Laplace rate before expanding, and the [guarded endpoint transfer](https://github.com/eliottcassidy2000/math/commit/2e5a0c1f53ef90f2da1efad4793b90f53a75cd5) suggested retaining the small interval of indices moved by the logarithmic cutoff.
