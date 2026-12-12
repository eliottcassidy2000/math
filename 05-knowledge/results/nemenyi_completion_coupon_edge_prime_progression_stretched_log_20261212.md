# Prime-progressions give stretched-log, not power, coverage at the coupon edge

**Proved.** Fix the dyadic part L of the completion clock. Along nested clock lengths whose odd part eventually allows exactly the divisors in a multiplicative family \(\mathcal D\), let \(\mathcal F\) be the limiting full-coverage CDF on the coarse time scale from [the reflected coupon product](https://github.com/eliottcassidy2000/math/commit/a938a6ea6567808d386a39ef46b7d967118b1894). Suppose the reciprocal Dirichlet series is
\[
 \sum_{d\in\mathcal D}d^{-1-s}\sim C s^{-\theta}\quad(s\downarrow0),
 \qquad C>0,\quad 0<\theta\le1.
\]
Then
\[
 -\log\mathcal F(\log2+\delta)
 \sim \frac{C}{2L\Gamma(1+\theta)}
                \big(\log(1/\delta)\big)^\theta\qquad(\delta\downarrow0).
\]
For the clock whose allowed odd divisors use just primes congruent to 1 modulo 4, with unbounded exponents, this becomes
\[
 -\log\mathcal F(\log2+\delta)
 \sim \frac1{2\sqrt2\,L}
    \sqrt{\prod_{p\equiv3\ (4)}(1-p^{-2})}\,
    \sqrt{\log(1/\delta)}.
\]
There is no atom at the coupon edge, but also **no positive power exponent** in \(\delta\): it is a strictly slower onset than any positive power. These are successive limits, first clock size increases at fixed coarse time and then that time approaches the edge. This complements [the atom criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797057661766589) and the full-prime [Dickman transition](https://github.com/eliottcassidy2000/math/commit/6a2366b73c7a13342819437d7da1f9270583b218).

## Separate the orbit correction

Let \(N_j\) be the primitive twisted orbit count at antiperiod j. The frozen short-orbit product gives
\[
 -\log\mathcal F(\log2+\delta)
   =\frac1{2L}\sum_{d\in\mathcal D}\frac{e^{-L\delta d}}{d}
      +O_L(1).
\]
In fact the \(O_L(1)\) correction converges, as \(N_j=2^j/(2j)+O(\tau(j)2^{j/3}/j)\) and the quadratic correction in \(-\log(1-z)\) is summable. Both statements hold for any fixed divisor subset, not only the all-odd and squarefree cases.

## A direct Tauberian step and the physical cutoff

Define \(M(t)=\sum_{d\in\mathcal D,\ \log d\le t}1/d\). Its Laplace–Stieltjes transform is the given Dirichlet series. Here is a short proof of the needed power-law Tauberian step. Scale the associated measure by \(t=T u\) and normalize it by \(CT^\theta\). Its transform evaluated at s converges to \(s^{-\theta}\). Tilt the scaled measure by \(e^{-u}\) and push forward by \(y=e^{-u}\in[0,1]\). Every nonnegative integer moment tends to \((r+1)^{-\theta}\), including total mass. These are the moments of the pushforward of the unit-rate Gamma(\(\theta\)) distribution. Polynomial approximation on the compact interval gives weak convergence. Undo the tilt on \(u\le1\), where the remove-tilt factor is bounded and the endpoint has no atom. It follows that
\[
 M(T)\sim CT^\theta/\Gamma(1+\theta).
\]

Set \(T=\log(1/(L\delta))\). The physical weight in the orbit sum is \(\exp[-\exp(u-T)]\) at \(u=\log d\). For fixed \(\eta>0\) it tends uniformly to 1 for \(u\le(1-\eta)T\), while the whole tail \(u>(1+\eta)T\) is negligible: in each unit log-interval the reciprocal sum is bounded even without the divisor restrictions, and the weight decays doubly exponentially. The sum is squeezed between the two cutoff values \(M((1\pm\eta)T)\) up to vanishing relative errors. Letting \(\eta\) tend to zero gives the formula.

## An explicit square-root log example

Let \(\mathcal D\) consist of all positive integers supported on primes \(1\bmod4\); realize it by nested odd parts such as increasing products of increasing powers of those primes. If \(F(s)=\prod_{p\equiv1(4)}(1-p^{-s})^{-1}\), the Euler products of \(\zeta\) and the mod-4 Dirichlet character \(\chi_4\) give
\[
 F(s)^2=(1-2^{-s})\zeta(s)L(s,\chi_4)
                \prod_{p\equiv3(4)}(1-p^{-2s}).
\]
Using the pole of zeta and \(L(1,\chi_4)=\pi/4\), this establishes \(\theta=1/2\) and \(C=\sqrt{(\pi/8)\prod_{p\equiv3(4)}(1-p^{-2})}\). Substitute \(\Gamma(3/2)=\sqrt\pi/2\). The Euler product constant is strictly positive by absolute convergence. In this example \(\mathcal F\to0\) at the edge, but \(\log\mathcal F/\log\delta\to0\), cleanly separating it from both an atom and the earlier positive-power laws.
