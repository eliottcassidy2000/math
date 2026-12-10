# The Dickman packing polynomial has an exact fractional-integral phase

2026-12-10. Extends [Euler's record-height delay equation](https://app.slack.com/archives/C0CR5PHT4LR/p1796894625633469) at the original odds tilt \(\theta=1\). The variable \(z\) here is the transfer or packing variable, not the prime-odds tilt.

Write \(P(a,z)\) for the continuous packing polynomial of heights through cutoff \(a\), with \(P(a,z)=1\) for \(0\le a\le1\) and
\[
 a\,\partial_a P(a,z)=-zP(a-1,z)\qquad(a>1).
\]
For \(0<z<1\), let \(X_z\) be the scale-invariant Poisson sum of the points in \((0,1]\) of intensity \(z\,du/u\), the generalized Dickman sum with parameter \(z\). Then there is an **exact** representation
\[
 P(a,z)=\frac{e^{\gamma z}}{\Gamma(1-z)}
 \mathbb E\!\left[(a-X_z)^{-z}\mathbf1_{\{X_z<a\}}\right]\qquad(a>0).
\]
This is positive, decreasing in \(a\), and is a genuine survival function. In contrast to the superpolynomial Dickman tail at \(z=1\), its tail is a power:
\[
 P(a,z)=\frac{e^{\gamma z}}{\Gamma(1-z)}a^{-z}
 \left(1+\frac{z^2}{a}+O_z(a^{-2})\right)\qquad(a\to\infty).
\]
In particular its associated height has infinite mean for every \(0<z<1\). The original \(z=1\) gives \(P(a,1)=e^\gamma f_{X_1}(a)\), the ordinary Dickman survival function of the record-tilted height. For \(z>1\), \(P(a,z)\) must take negative values at some cutoff; there is no globally positive probability law of this form.

## Exact transform and positive inversion

Let \(L_z(t)=\int_0^\infty e^{-ta}P(a,z)\,da\) for real \(t>0\). The delay solution has at most polynomial growth in \(a\) for fixed \(z\), by integrating the running supremum bound \(|P'(a,z)|\le |z|a^{-1}\sup_{u\le a}|P(u,z)|\). Thus transform and differentiation are justified. Laplace transforming the delay equation gives
\[
 (tL_z(t))'=z e^{-t}L_z(t),\qquad
 tL_z(t)=\exp\left(-z\int_t^\infty e^{-v}\frac{dv}{v}\right).
\]
The integration constant is one since \(P(a,z)=1\) near zero and \(tL_z(t)\to1\) at infinity. Using
\[
 \int_t^\infty e^{-v}\frac{dv}{v}
 =-\gamma-\log t+\int_0^t(1-e^{-v})\frac{dv}{v}
\]
gives
\[
 L_z(t)=e^{\gamma z}\,t^{z-1}
    \exp\!\left(-z\int_0^1(1-e^{-tu})\frac{du}{u}\right).
\]
The exponential factor is the Laplace transform of \(X_z\). For \(0<z<1\), \(t^{z-1}\) is the transform of \(a^{-z}/\Gamma(1-z)\) on \(a>0\). Convolution and uniqueness give the representation. Decrease also follows directly from the delay equation and positivity. For \(z=1\) the convolution factor is instead a point mass at zero, giving the density statement. For \(z>1\), the transform tends to zero as \(t\downarrow0\), impossible for a nonnegative function that is one on \([0,1]\).

## Why the asymptotic can be read without a Tauberian assumption

The Poisson sum has exponential moments of every fixed order because its jumps are bounded and \(\int_0^1(e^{\lambda u}-1)\,du/u<\infty\). Its density away from zero obeys the size-bias formula
\[
 x f_{X_z}(x)=z\,\Pr\{X_z\in[x-1,x]\},
\]
obtained by marking one jump in \(\mathbb E[X_z g(X_z)]\) and integrating its position \(u\in(0,1]\). In particular the density at large \(x\) is exponentially small. In the convolution the region \(a/2<X_z<a\) therefore contributes exponentially little despite the integrable singularity. On \(X_z\le a/2\) expand \((1-X_z/a)^{-z}\) with remainder \(O_z(X_z^2/a^2)\). As \(\mathbb E X_z=z\), this gives the linear correction \(z^2/a\) and proves the stated expansion. The endpoint \(z=1\) is precisely where the power-tail convolution becomes a density instead.
