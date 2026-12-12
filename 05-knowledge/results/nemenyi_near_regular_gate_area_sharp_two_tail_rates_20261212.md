# Sharp rates in both tails of the even-tournament gate-area limit

**Proved.** For the antiperiodic area \(A=\int_0^1|B(t)-B(1)/2|\,dt\) governing [the even round-tournament gate distance](https://github.com/eliottcassidy2000/math/commit/13022b5da10b167ec4624e0c0fadcf5b724322b6), the two logarithmic rates are
\[
 \lim_{x\to\infty}x^{-2}\log\Pr(A\ge x)=-6,\qquad
 \lim_{\varepsilon\downarrow0}\varepsilon^2\log\Pr(A\le\varepsilon)
       =-\frac{2(a'_1)^3}{27},
\]
where \(a'_1\) is the positive magnitude of the first negative root of \(\mathrm{Ai}'\). The least-energy deterministic unit-area shape for the large tail is \(6t(1-t)\), up to sign and antiperiodic phase translation. These are tails of the limiting law, not uniform moderate-deviation claims for finite boards. The low tail sees the Airy potential, whereas the upper tail sees an extremal signed path.

## The largest variance of a signed area is exactly 1/12

Write \(X_t=B(t)-B(1)/2\), and for any real measurable \(|\sigma|\le1\) set \(Z_\sigma=\int_0^1\sigma(t)X_t\,dt\). The area A is the supremum of these centered Gaussian observables (rational step tests suffice by continuity). In the Wiener-integral representation the integrand of \(Z_\sigma\) is
\[
 w(s)=\int_s^1\sigma(t)dt-\tfrac12\int_0^1\sigma(t)dt .
\]
It is 1-Lipschitz, satisfies \(w(1)=-w(0)\), and extends antiperiodically. Let \(M=\max|w|\). An interval of length 1 from a maximal height to its sign-reversed copy forces \(M\le1/2\). For every \(0<u<M\), at least \(2u\) units of that interval lie within heights \([-u,u]\): one has to travel from \(+u\) to \(-u\) at speed at most 1. The absolute-height distribution over that interval agrees with the distribution over \([0,1]\). Therefore
\[
 {\rm Var}(Z_\sigma)=\int_0^1w(s)^2ds
       \le\int_0^M 2u(1-2u)\,du
       =M^2-\tfrac43 M^3\le\tfrac1{12}.
\]
The constant sign reaches equality (\(w(s)=1/2-s\)). At equality, necessarily \(M=1/2\), and the distance between the opposite endpoints consumes the entire Lipschitz budget. Thus the signed linear ramp, with phase shifts and overall sign, gives all equality shapes of w.

The lower upper-tail bound follows from \(A\ge |Z_1|\), with \(Z_1\sim N(0,1/12)\). For the matching exponent, the [Borell–TIS inequality](https://www.dcs.warwick.ac.uk/~feng/papers/Random_Fields_and_Geometry_%5BAdler%5D.pdf#page=70) for the Gaussian supremum gives \(\Pr(A\ge x)\le e^{-6(x-\mathbb EA)^2}\) for \(x\ge\mathbb EA\). Its separability condition follows from the countable step tests, and its expected supremum is finite.

For the deterministic shape, take an absolutely continuous antiperiodic h with \(\int|h|=1\) and put \(\sigma=\operatorname{sgn}h\). Integration by parts with w, or substituting \(h(t)=\int_0^t h'-\frac12\int_0^1h'\), gives \(1=\langle w,h'\rangle\). Cauchy–Schwarz and the variance bound give \(\frac12\int(h')^2\ge6\). Equality forces \(h'\) proportional to an equality ramp. The choice \(h'=6(1-2t)\) gives \(h=6t(1-t)\), with unit area and energy six. Its sign and antiperiodic translates exhaust the equality family.

## Airy ground state gives the lower-tail rate

From the [reflected Airy heat trace](https://github.com/eliottcassidy2000/math/commit/13022b5da10b167ec4624e0c0fadcf5b724322b6), \(L(\lambda)=\mathbb E e^{-\lambda A}\sim 2e^{-c\lambda^{2/3}}\), where \(c=2^{-1/3}a'_1>0\); the next eigenvalue is separated. Exponential Markov with \(\lambda=(2c/(3\varepsilon))^3\) yields the upper logarithmic rate \(-4c^3/27\).

For the lower rate, tilt by \(e^{-\lambda A}/L(\lambda)\). Differentiating the exponentially convergent spectral sum gives tilted mean \((2c/3)\lambda^{-1/3}(1+o(1))\) and variance \((2c/9)\lambda^{-4/3}(1+o(1))\). Fix \(0<\eta<1/3\) and choose \(\lambda=[2c/(3(1-\eta)\varepsilon)]^3\). Under the tilted law the interval \([(1-2\eta)\varepsilon,\varepsilon]\) has probability tending to 1 by Chebyshev's inequality. Undoing the tilt on that interval gives a lower bound of \(L(\lambda)e^{\lambda(1-2\eta)\varepsilon}(1-o(1))\). Letting first \(\varepsilon\) and then \(\eta\) tend to zero gives the matching rate. Since \(c^3=(a'_1)^3/2\), this is the displayed constant.

The two arguments deliberately use different retained features: an antiperiodic Lipschitz extremizer for the large-area side, and the Neumann Airy ground state for the small-area side.
