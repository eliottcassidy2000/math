# The gate-to-gate overlap has an explicit Bessel spectrum

**Proved.** In [the two-nearest-completion Brownian limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797057133256049), the correlation field \(C(t)\) has mean integrated square \(1-8/\pi^2\). The first odd harmonic pair supplies about **95.33%** of that energy. Nevertheless the mean-square change at a small shift is asymptotic to \(8t^2\log(1/|t|)/\pi^2\), so the field is not differentiable in mean square. This is a spectrum of the limiting overlap field, not a claim that one mode determines the optimum alignment.

## Sign covariance and the Fourier dictionary

Let \(A_i(x)=B_i(x)-B_i(1)/2\) on \([0,1]\) for independent standard Brownian motions, and let \(f_i=\operatorname{sign} A_i\), extended by \(f_i(x+1)=-f_i(x)\). The limit of normalized gate-to-gate distance is \(D=(1-\|C\|_\infty)/2\), where
\[
 C(t)=\int_0^1 f_1(x)f_2(x-t)\,dx.
\]
The underlying Gaussian process \(A_i\) has variance \(1/4\) and correlation \(1-2|x-y|\) on \([0,1]\). Its antiperiodic extension has stationary covariance, by the same formula and the seam sign. For two centered jointly Gaussian variables of correlation \(\rho\), their sign product has expectation \(2\arcsin(\rho)/\pi\): represent them as projections of an isotropic two-dimensional normal onto axes at angle \(\arccos\rho\) and count the differing wedges. Thus one sign field has covariance \(K(t)=2\arcsin(1-2t)/\pi\) on \(0\le t\le1\), with even, antiperiodic continuation.

Use the orthonormal odd modes \(e^{i\pi nt}\), \(n\in 2\mathbb Z+1\), on the interval of length one. The sign spectrum \(q_n=\mathbb E|\widehat f_i(n)|^2\) is the coefficient of \(K\) at \(n\): integrate the product against the stationary covariance, or apply Fubini to the pathwise circular autocorrelation. Integration by parts, with endpoint terms canceling at odd \(n\), uses \(K'(t)=-2/(\pi\sqrt{t(1-t)})\) and gives for positive odd \(n\)
\[
 q_n=q_{-n}=\frac{2(-1)^{(n-1)/2}}{\pi n}\,J_0(\pi n/2).
\]
Indeed substitute \(t=(1+\cos\theta)/2\) in the derivative integral and use [Bessel's integral](https://dlmf.nist.gov/10.9.E1). This turns the covariance of Brownian sign comparisons into a concrete arithmetic list of mode weights.

Pathwise \(\widehat C(n)=\widehat f_1(n)\overline{\widehat f_2(n)}\). The series is absolutely convergent by Cauchy–Schwarz since each sign field has \(L^2\) norm one; it represents \(C\) everywhere by continuity of translation. Independence of the two fields gives \(\mathbb E|\widehat C(n)|^2=q_n^2\), and stationarity makes distinct modes orthogonal in expectation. Consequently
\[
 \mathbb E\int_0^1 |C(t)|^2\,dt=\sum_{n\ {\rm odd}}q_n^2
 =\int_0^1 K(t)^2\,dt=1-\frac8{\pi^2}.
\]
The last integral follows by substituting \(y=1-2t\), followed by \(y=\sin u\). The first pair's fraction is \(2q_1^2/(1-8/\pi^2)=0.953293\ldots\). Numerically midpoint quadrature gave \(q_1=0.3004853\ldots\), \(q_3=0.0564167\ldots\), \(q_5=0.0260082\ldots\); summing the first 64 positive-and-negative pairs accounts for \(0.1894280\ldots\) out of the total \(0.1894305\ldots\).

## A quantitative alignment bound and the fine-scale cusp

For any real antiperiodic \(g\), rotate the phase of its first Fourier coefficient to see \(|\widehat g(1)|\le(2/\pi)\|g\|_\infty\). In particular \(\mathbb E|\widehat f_i(1)|\ge(\pi/2)q_1\), since its absolute value is bounded by \(2/\pi\). The product rule and independence give \(\mathbb E\|C\|_\infty\ge\pi^3q_1^2/8\). Thus the limiting mean normalized distance has the rigorous numerical upper bound
\[
 \mathbb ED\le \frac12-\frac{\pi^3q_1^2}{16}=0.325025\ldots.
\]
The finite normalized distances are bounded, so this also bounds their asymptotic mean.

By the [large-argument Bessel expansion](https://dlmf.nist.gov/10.17), \(q_n=2\sqrt2/(\pi^2 n^{3/2})+O(n^{-5/2})\) along positive odd \(n\). Hence
\[
 \mathbb E|C(t)-C(0)|^2
   =4\sum_{n>0,\ {\rm odd}} q_n^2(1-\cos(\pi nt))
   =\frac{8}{\pi^2}t^2\log(1/|t|)+O(t^2).
\]
For the last step use the quadratic Taylor term up to \(n\le 1/|t|\), the \(n^{-3}\) bound on the remaining tail, and \(\sum_{n\le y,\ n\ {\rm odd}}1/n=(\log y)/2+O(1)\). Both the Taylor remainder and the subleading spectrum contribute \(O(t^2)\). The first harmonic almost saturates the global mean-square energy, but no finite cut of the spectrum reproduces this logarithmic local roughness.
