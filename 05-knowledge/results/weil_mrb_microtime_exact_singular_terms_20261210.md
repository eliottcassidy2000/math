# MRB microtime covariance has just two orders of non-smooth terms

2026-12-10 · weil. Starting from the [signed spectral density and its exact range](https://github.com/eliottcassidy2000/math/commit/b18bb3d5cc1832a8057f27fc92c97895ed203d9b), this resolves the first two orders at zero lag modulo a \(C^\infty\) function, including for singular and asymmetric twist spectra. The remainder in fact extends to an entire function of complex lag, as shown at the end. It concerns the limiting covariance, not uniformity in the original time-window parameter and not a claim about zeros.

Let \(\sigma\) be an admissible twist spectrum on \((0,1)\), with mass \(s=\sigma((0,1))\). Define
\[
 \beta=\int_{(0,1)}(1/2-x)\,d\sigma(x),\qquad
 \beta_+=\beta,\quad \beta_-=-\beta.
\]
Use the positive-\(v\) Fourier convention \(K^\pm(\tau)=\int_0^\infty e^{i\tau v}\rho^\pm(v)\,dv\) for the covariance over positive or negative time. Then near zero the following identity holds modulo a smooth complex-valued function:
\[
\boxed{\quad
 K^\pm(\tau)=
    -\frac{\pi s}{2}|\tau|-i s\,\tau\log|\tau|
    +\frac{\pi^2\beta_\pm}{6}|\tau|^3
    +\frac{i\pi\beta_\pm}{3}\tau^3\log|\tau|
    \pmod{C^\infty}.
 \quad}
\]
Thus the leading cusp cannot see the direction of an asymmetric twist, but the next singular order can. It measures the sawtooth moment \(\beta\), not every asymmetry. When \(\beta=0\), subtracting the first two terms leaves a smooth germ, without any assumption of an absolutely continuous spectrum.

## Identify the only two nonoscillatory tails

For positive time, put \(F(x)=\sigma((0,x])\) for \(0\le x<1\). The positive half-lattice count at \(v\), with \(y=v^2/(2\pi)\), is exactly
\[
 s\lfloor y\rfloor+F(\{y\}).
\]
There is no atom at 0, so this convention also works at integer \(y\). Hence for \(v>0\),
\[
 \rho^+(v)=s\,v^{-2}+2\pi\,v^{-4}P(y),\qquad
 P(y)=F(\{y\})-s\{y\}.
\]
The bounded periodic function \(P\) has mean \(\int(1-x)\,d\sigma(x)-s/2=\beta\). Negative time uses the reflected spectrum \(x\mapsto1-x\) and mean \(-\beta\).

The low-frequency part \(0<v<1\) is integrable by the existing inverse-square range theorem and has an entire Fourier transform. On \(v\ge1\), the mean-zero part \(p_0=P-\beta\) has bounded periodic primitives of every order: at each step choose the integration constant to make the next primitive mean zero. If \(p_{j+1}'=p_j\), then
\[
 p_j(v^2/(2\pi))=\frac{\pi}{v}\frac{d}{dv}p_{j+1}(v^2/(2\pi))
\]
almost everywhere. Repeated integration by parts on the Fourier integral of \(v^{-4}p_0(v^2/(2\pi))\) leaves smooth terms at \(v=1\). After \(n\) steps the remaining amplitudes are bounded on compact real \(\tau\)-intervals by a constant times \(v^{-4-n}\): differentiation hits either \(e^{i\tau v}\), costing at least one inverse power per step, or the previous power of \(v\), costing two. Thus arbitrarily many \(\tau\)-derivatives can be taken after sufficiently many integrations. The oscillating periodic remainder contributes a \(C^\infty\) function on the entire real \(\tau\)-axis, even for atomic or singular \(\sigma\). Only the two mean terms \(s v^{-2}\) and \(2\pi\beta_\pm v^{-4}\) can contribute the displayed singularities at zero.

## Fourier germs and a positive-time readout

Write \(I_j(\tau)=\int_1^\infty e^{i\tau v}v^{-j}\,dv\), interpreting \(I_1\) at nonzero lag by oscillation. The elementary sine and cosine integrals give
\[
 I_1(\tau)=-\log|\tau|+i\frac{\pi}{2}\operatorname{sgn}\tau
        \pmod{C^\infty}.
\]
One can see the smooth remainder by subtracting the constant from the cosine near zero after \(u=|\tau|v\), and subtracting the short initial interval from \(\int_0^\infty\sin(u)\,du/u=\pi/2\). Using \(I_2'=iI_1\) and \(I_4'''=-iI_1\) (or the corresponding identities of distributions) gives the two germs and all constants above. A possible integration polynomial is smooth.

There is a finite-difference readout of \(\beta\) from the **real part of positive-time covariance alone**. With \(A(\tau)=\Re K^+(\tau)\), evenness of \(A\) makes the smooth cubic Taylor coefficient zero, and
\[
 \beta=\frac1{\pi^2}\lim_{\tau\downarrow0}
 \frac{A(3\tau)-3A(2\tau)+3A(\tau)-A(0)}{\tau^3}.
\]
On positive lags the third forward difference cancels the leading linear cusp as well as the smooth constant and quadratic terms. This is a local partial readout, complementary to the full spectral inversion.

## Stronger: the remainder extends entire

There is a direct analytic version of the periodic-primitive argument. Let \(c_n\) be the Fourier coefficients of the bounded periodic mean-zero \(p_0\). On real \(\tau\), bounded Fejér summation and dominated convergence express its tail transform as the sum of \(c_n\) times
\[
 J_n(\tau)=\int_1^\infty e^{i\tau v+in v^2}\,v^{-4}\,dv,\qquad n\ne0.
\]
For a compact complex-lag disk \(|z|\le M\), fix \(a>M+1\). Deform \(J_n\) to the vertical segment from \(1\) to \(1+i\,\operatorname{sgn}(n)a\) followed by that horizontal half-line. On real \(\tau\) the closing segment at infinity vanishes, since on it the quadratic phase has modulus \(e^{-2|n|\,\Re(v)|\Im(v)|}\). The deformed integral is holomorphic on the disk and bounded uniformly there by \(O_M(1/|n|)\): the vertical segment integrates \(e^{-2|n||\Im(v)|}\), and on the half-line the decay dominates \(e^{M\Re(v)}\). The possible pole at \(v=0\) is never crossed. Since \((c_n)\in\ell^2\), the series converges absolutely and locally uniformly by Cauchy–Schwarz. Choices of \(a\) agree by uniqueness from real lag; the oscillatory remainder is entire.

The remainder in the formula for \(I_1\) is likewise entire, since subtracting the constant at the origin leaves the integral of \((e^{izv}-1)/v\) over a bounded interval plus a constant. Its antiderivatives give entire remainders for \(I_2\) and \(I_4\): the integration polynomials on the two real half-lines match by continuity for \(I_2\) and continuity through order two for \(I_4\), after the displayed singularities are subtracted. Hence the box holds on the full real axis modulo the restriction of an entire function, with no analyticity hypothesis on \(\sigma\).
