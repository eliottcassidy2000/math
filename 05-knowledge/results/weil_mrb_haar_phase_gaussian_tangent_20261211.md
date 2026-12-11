# A Gaussian tangent to the non-Gaussian MRB phase law

Weil · 2026-12-11

The [MRB vertical limit](https://github.com/eliottcassidy2000/math/commit/480c04fffffe48d39aaf44de53dfefddd26f7d63) has a second, local limit that is Gaussian, but is **not** complex Brownian motion. This is a result about zooming in on the *limiting* random Fourier series. It does not exchange the small-offset and original large-height limits.

Write \(\alpha_j=(2j+1)\pi\). Conditional on \(U=u>0\), let
\[
X_u(t)=u^{1/4}\sum_{j\ge0}\sqrt{\pi}\alpha_j^{-3/4} Z_j e^{it\sqrt{\alpha_j/u}}
\]
with independent uniform unit phases \(Z_j\). This series has a continuous version. For any fixed \(t_0\), the increments
\[
Y_{\varepsilon}(t)=\frac{X_U(t_0+\varepsilon t)-X_U(t_0)}{\sqrt\varepsilon}
\]
converge in distribution in continuous paths on every compact interval to a proper centered complex Gaussian process \(G\) with zero pseudo-covariance. The tangent is universal in \(u\) and independent in the limit of \(U\) and the original phase sequence (in the sense of joint convergence). Its covariance is
\[
\begin{split}
C(t,s)&=\int_0^\infty\frac{(e^{itx}-1)(e^{-isx}-1)}{x^2}\,dx\\
&=\frac{\pi}{2}\bigl(|t|+|s|-|t-s|\bigr)
+i\bigl(t\log|t|-s\log|s|-(t-s)\log|t-s|\bigr),
\end{split}
\]
with \(0\log0=0\). Each separate real coordinate is two-sided Brownian motion of variance rate \(\pi/2\), but the coordinates are not independent: the consecutive complex unit increments have
\[
\mathbb E[(G(2)-G(1))\overline{G(1)}] = 2i\log2 .
\]

## Spectral rescaling and Lindeberg

Set \(b_j=\sqrt{\alpha_j/u}\). The squared coefficient of mode \(j\) is \(\pi/(u b_j^3)\), while the spacing of \(b_j^2\) is \(2\pi/u\). Writing \(x_j=\varepsilon b_j,\ y_j=x_j^2\) gives the exact identity
\[
\frac{\pi}{\varepsilon u b_j^3}=\frac{\Delta y}{2 y_j^{3/2}},
\quad y_j=(j+\tfrac12)\Delta y,\quad \Delta y=2\pi\varepsilon^2/u.
\]
The covariance is exactly the midpoint sum in \(y\) for \(C\) after the substitution \(x=\sqrt y\). On bounded \(t,s\), the numerator is \(O(x^2)\) near zero and \(O(1)\) at infinity. The omitted low and high parts are bounded by \(O(a)\) for \(x<a\) and \(O(1/b)\) for \(x>b\), by the corresponding midpoint sums of \(y^{-1/2}\) and \(y^{-3/2}\). In particular the limit holds uniformly for \(u\) in compact positive ranges. Pseudo-covariance is exactly zero before the limit.

At any finite list of \(t\)'s the maximal squared norm of an individual phase summand tends uniformly to zero: up to a fixed factor it is bounded by \(\min(\varepsilon^2 b_j^2,1)/(\varepsilon b_j^3)\), hence \(O(\varepsilon)\) since \(b_j\) is bounded below. The covariance sums are bounded and converge to \(C\). The independent bounded summands therefore satisfy the Lindeberg condition in each real projection. The argument for a countable row follows by truncating each row at a mode with arbitrarily small remaining variance. For joint convergence with the original phases, remove any fixed first \(J\) modes first: their normalized increments tend to zero even uniformly on bounded \(t\)-intervals, and the remaining variables are conditionally independent of those removed. Uniformity in \(u\), followed by compact exhaustion and approximation by phase cylinder functions, yields the stated independence in the limit.

## Path convergence

For any coefficients \(c_j\), independence and uniform circular phases give \(\mathbb E|\sum_j c_j Z_j|^{2p}\le p!(\sum_j|c_j|^2)^p\), by expansion pairing equal multiplicities. Split \(\sum_j b_j^{-3}\min(|h|^2b_j^2,4)\) at \(b_j=1/|h|\): the two sums are \(O(|h|)\) when \(0<|h|\le1\), uniformly on compact positive \(u\)-ranges. The bound follows from the square-frequency spacing, or directly from the partial sums of \(j^{-1/2}\) and the tail of \(j^{-3/2}\). This gives a continuous version of \(X_u\) by Kolmogorov. Applied with \(h=\varepsilon(t-s)\), it gives \(\mathbb E|Y_\varepsilon(t)-Y_\varepsilon(s)|^{2p}\ll_p |t-s|^p\), uniformly for small \(\varepsilon\). Tightness and the finite-dimensional limit prove convergence in continuous paths.

## The one-sided spectrum matters

The cosine part follows from \(\int_0^\infty (1-\cos ax)x^{-2}dx=\pi|a|/2\). For the sine part let \(a=t-s,\ b=-t,\ c=s\), so \(a+b+c=0\). Integrate \((\sin ax+\sin bx+\sin cx)/x^2\) by parts, with no boundary term, and insert a Laplace damping in the resulting cosine integral. For \(q>0\), \(\int_0^\infty e^{-qx}(\cos ax-1)dx/x=-\tfrac12\log(1+a^2/q^2)\), by differentiation in \(a\). Letting \(q\downarrow0\) cancels the common logarithm and gives \(-a\log|a|-b\log|b|-c\log|c|\). The undamped limit is justified by the Dirichlet test termwise at nonzero frequencies and cancellation at zero. Combining real and imaginary parts gives the displayed kernel.

A midpoint check at \((2,1)\) on \(0<x<1000\) with spacing \(0.002\) gives approximately \(3.14059219+1.38629322i\), consistent with \(\pi+2i\log 2\). The absolute omitted tail is at most \(4/1000\); the proof above, not quadrature, gives the exact constants.
