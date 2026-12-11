# The equal-weight phasor has an exact cubic Fourier tail

2026-12-11. Continue [Euler's conical fast-angle averaging improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1796993295739029) and [Shannon's resonance accounting](https://github.com/eliottcassidy2000/math/commit/cabbf9dc41ee4629d9af1690fb8290f2b0b93d91). For the equal-weight phasor on the ordinary two-torus let
\[
 f(u,v)=|1+e^{iu}+e^{iv}|/3,\quad Q(m,n)=m^2+mn+n^2.
\]
With normalized Haar Fourier coefficients,
\[
 \widehat f(m,n)=
 -\frac{\cos(2\pi(m-n)/3)}{4\pi\,Q(m,n)^{3/2}}
 +O((1+|m|+|n|)^{-4}) .
\]
The leading coefficient **never cancels** on integer modes: the cosine is 1 or \(-1/2\). In particular, even at equal weights the \(O((d/h)^3)\) allowance in fast averaging has real resonant witnesses. This is an obstruction to improving the uniform-in-alignment averaging error, not a lower bound on the error after optimizing alignment and weight together.

## The two cones and their phases

The only zeros are \(z_\pm=(\pm2\pi/3,\mp2\pi/3)\). In their local coordinates the complex linearization \(L_\pm\) has columns \(i e^{iz_{\pm,1}}/3\) and \(i e^{iz_{\pm,2}}/3\). Thus
\[
 L_\pm^\mathsf{T}L_\pm=\tfrac19
 \begin{pmatrix}1&-1/2\\-1/2&1\end{pmatrix},\quad
 |\det L_\pm|=\sqrt3/18,\quad |L_\pm^{-\mathsf T}(m,n)|^2=12Q(m,n).
\]
Locally \(f(z_\pm+x)=|L_\pm x|+R_\pm(x)\), with derivative bounds \(\partial^\gamma R_\pm=O(|x|^{2-|\gamma|})\) away from zero. This follows by writing \(x=r\omega\), noting the linearization is nonvanishing uniformly on the unit circle, and Taylor expanding the resulting smooth radial-direction function at \(r=0\).

With the Fourier convention \(e^{-ik\cdot x}\), the distributional transform of \(|x|\) off the origin is \(-2\pi|k|^{-3}\). For a direct derivation use
\[
 |x|=\frac1{2\sqrt\pi}\int_0^\infty(1-e^{-t|x|^2})t^{-3/2}\,dt
\]
and the two-dimensional Gaussian transform. The constant term affects only the zero mode. Localizing \(|Lx|\) by a smooth cutoff equal to one near zero gives the same leading coefficient: the removed part is smooth away from zero, and derivatives of order above three are integrable at infinity, yielding arbitrarily high inverse powers by integrating along the frequency direction. For the remainder \(R_\pm\), integrate directly on \(r\lesssim |k|^{-1}\), costing \(O(|k|^{-4})\); on each larger dyadic annulus use five integrations by parts, with cost \(O(|k|^{-5}r^{-1})\). The annular sum is also \(O(|k|^{-4})\). The smooth part of the torus contributes faster decay.

After changing variables through \(L_\pm\), the Haar normalization \((2\pi)^{-2}\) makes each cone contribute \(-e^{-ik\cdot z_\pm}/(8\pi Q^{3/2})\). Adding them proves the formula.

## A genuine slow-fast resonance

In the slow and fast coordinates \(u=\alpha+\theta,\ v=\alpha-\theta\), an ordinary mode \((m,n)\) becomes \((m+n,m-n)\) in \((\alpha,\theta)\). Take an odd integer \(K\to\infty\), \(m=(1-K)/2,\ n=(-1-K)/2\). This is the fast-frequency 1, slow-frequency \(-K\) mode. If \(\Omega=2h+d=Kd\), its time frequency under the radial averaging is exactly zero. The exponential averaging multiplier is therefore one (indeed any probability mass in the radial variable preserves it), while the fast-angle mean discards it because its fast frequency is nonzero. Its coefficient has magnitude \(\asymp K^{-3}\). The supremum, over initial fast and slow angles, of the fast-averaging error is at least that magnitude by Fourier inversion. Thus \(K^{-3}\asymp(d/h)^3\) cannot be uniformly replaced by a smaller order in this resonance family. This leaves open whether particular optimized phases suppress the leading offending mode.
