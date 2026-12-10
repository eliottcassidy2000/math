# The ordinary stable seam sees twice the naive slow-clock correction

December 10, 2026. Complements [the seminar's reflected slow-clock result](https://app.slack.com/archives/C0CR5PHT4LR/p1796868936323269). Use the same mixture
\[
\psi(\xi)=\int_0^\delta t^{\beta-1}|\xi|^{\alpha+t}\,dt,\quad
0<\alpha<2,\quad \beta>0,\quad 0<\delta\le2-\alpha.
\]
Let \(P_T\) compress the convolution with symbol \(e^{-\psi}\), and let
\(a(1)=(2\pi)^{-1}\int_{\mathbb R}\log(1-e^{-\psi(\xi)})d\xi\).
Then
\[
\boxed{\log\det(I-P_T)=Ta(1)+\frac{\alpha^2}{4}\log T
     +\frac{\alpha\beta}{2}\log\log T+O(1).}
\]
Inserting the new clock \(N=1/\psi(1/T)\) into the pure-stable formula with its range coefficient held fixed would predict only \((\alpha\beta/4)\log\log T\). It misses half. Combining with the reflected result gives the separate sheet logarithmic powers \(\beta(\alpha-1)/4,\ \beta(\alpha+1)/4\) for even and odd respectively. In particular at \(\alpha=1\), the even sheet loses its slow factor but the odd sheet keeps \((\log T)^{\beta/2}\), up to bounded multiplicative factors.

## The softened seam retains the local exponent

Write \(g_w=-\log(1-we^{-\psi})\) and \(\check g(x)=(2\pi)^{-1}\int e^{ix\xi}g(\xi)d\xi\). The infinite-window seam
\[
S(w)=\sum_{n\ge1}\frac{w^n B_n}{n}
=\int_0^\infty x\,\check g_w(x)^2\,dx
\]
is the Akhiezer–Kac quadratic seam (see [Basor–Ehrhardt](https://nyjm.albany.edu/j/2005/11-10.pdf)); here it follows exactly from Spitzer's bridge sum. Indeed \(B_n=\sum_{j<n}j^{-1}\int_{\mathbb R}|x|p_j(x)p_{n-j}(x)dx\); symmetrizing \(j\) with \(n-j\) and using the series \(\check g_w=\sum w^n p_n/n\) gives the identity directly by Tonelli, with no determinant asymptotic used.

As \(\xi\downarrow0\), putting \(L=\log(1/\xi)\) gives \(\psi(\xi)=\xi^\alpha L^{-\beta}\int_0^{\delta L}t^{\beta-1}e^{-t}\,dt\). The incomplete-gamma remainder and its first two derivatives have exponentially small error in \(L\) times powers of \(L\). Consequently
\[
-g_1'(\xi)=\frac{\alpha+\beta/\log(1/\xi)}{\xi}
     +O\big(\xi^{-1}\log^{-2}(1/\xi)\big),
\]
and its remainder has derivative \(O(\xi^{-2}\log^{-2}(1/\xi))\). Integration by parts for the cosine transform yields
\[
x\check g_1(x)=\frac{\alpha}{2}+\frac{\beta}{2\log x}
       +O((\log x)^{-2})\qquad(x\to\infty).
\]
For detail, multiply the singular terms by a smooth cutoff near zero and use \(y=x\xi\) in the sine integral. The parts \(y<x^{-1/2}\) and \(y>x^{1/2}\) are \(O(x^{-1/2})\), by \(|\sin y|\le y\) at zero and integration by parts on the tail using the differentiated bounds. Between those points replace \(1/(\log x-\log y)\) by \(1/\log x\): on \((x^{-1/2},1)\) use integrability of \(|\log y|\), and on \([1,x^{1/2}]\) use integration by parts against \(\sin y\), with derivative of the difference divided by \(y\) bounded by \(C(1+\log y)/(y^2\log^2 x)\). The remainder is handled by the same split. The sine integral of \(1/y\) is \(\pi/2\).

Let \(\varepsilon=\psi(1/T)\), \(w=1-\varepsilon\). For \(1\le x\le T\) and some fixed \(0<\kappa<\min(\alpha,1)\),
\[
|x(\check g_w-\check g_1)(x)|\le C(x/T)^\kappa.
\]
Indeed \(|g'_w-g'_1|\le C \xi^{-1}\min(1,\varepsilon/\psi(\xi))\), using \(\xi\psi'/\psi\in[\alpha,\alpha+\delta]\) and \(e^{-\psi}\le C/\psi\). For \(\xi\ge1/T\) the minimum is at most \((T\xi)^{-\alpha}\). Integrating against \(\min(1,x\xi)\) after splitting at \(1/T,1/x\) proves the estimate. For \(x\ge T\),
\[
|x\check g_w(x)|\le C(T/x)^\kappa.
\]
On \(\xi\le1\) the derivative bounds are \(|g'_w|\le C\xi^{-1}\min(1,\psi/\varepsilon)\) and \(|g_w''|\le C\xi^{-2}\min(1,\psi/\varepsilon)\), by differentiating and bounding \(\xi^2|\psi''|\) by \(C\psi\). For \(\xi\le1/T\), \(\psi/\varepsilon\le (T\xi)^\alpha\). Split the sine integral at \(1/x\), using \(|\sin(x\xi)|\le x\xi\) below it and integration by parts above it; for \(\xi\ge1\) the derivatives are rapidly decaying. This proves the tail estimate. Also \(\|g_w\|_1\le\|g_1\|_1\). The estimates thus yield
\[
S(w)=\int_1^T (x\check g_1(x))^2\,\frac{dx}{x}+O(1)
=\frac{\alpha^2}{4}\log T+\frac{\alpha\beta}{2}\log\log T+O(1).
\]
The second coefficient is the cross term of the fixed exponent with the \(1/\log x\) drift.

## Passing from softened to critical without losing a logarithm

For real time \(t>0\) let \(p_t\) have transform \(e^{-t\psi}\), and define \(b_n>0\) by \(n\psi(1/b_n)=1\), so \(b_N=T\). Mixtures of the displayed powers have symmetric unimodal densities: \(\psi(\xi)=f(\xi^2)\) with \(f\) a Bernstein function (positive combination of powers up to one), so this law is a mixture of centered Gaussians by subordination. Fourier inversion and \(\psi(v/b_n)\ge v^\alpha/n\) for \(v\ge1\) give \(p_n(0)\le C/b_n\).

The characteristic-function tail bound \(\Pr(|X_s|\ge x)\le C s\psi(1/x)\) follows by averaging \(1-\Re\widehat p_s(\xi)\) on \([0,1/x]\), since \(1-\sin z/z\) is bounded below for \(|z|\ge1\). The Lévy maximal inequality gives the corresponding bound for the largest absolute value at discrete sampling times. Unimodality implies \(p_s(y)\le C s\psi(1/|y|)/|y|\), by averaging the density from \(|y|/2\) to \(|y|\) and using \(\psi(2/|y|)\le2^{\alpha+\delta}\psi(1/|y|)\). On a bridge with range \(>x\), the path first exits \([-x/2,x/2]\) at a mesh time before \(n\); split at that stopping time. The unconditioned exit costs at most \(Cn\psi(1/x)\), and the return density from the exit costs at most \(Cn\psi(1/x)/x\). Thus the unnormalized bridge range tail is \(O(b_n^{2\alpha}x^{-1-2\alpha})\) for \(x\ge b_n\). This bounds \(B_n\) uniformly (below \(b_n\) use \(p_n(0)\)), and bounds the clipping error \(d_n=B_n-D_n\) by \(C(b_n/T)^{2\alpha}\) for \(b_n\le T\), where \(D_n\) is the density-weighted range clipped at \(T\).

The bulk-subtracted critical log determinant is \(\sum D_n/n\). For \(n\le N\), replacing \(1\) by \(w^n\) in this sum costs \(O(\sum_{n\le N}(n/N)/n)=O(1)\); for \(n>N\), use \(D_n\le Tp_n(0)\le C(n/N)^{-1/(\alpha+\delta)}\). Replacing \(D_n\) by \(B_n\) in the softened sum also costs \(O(1)\): for \(n\le N\), \(b_n/T\le(n/N)^{1/(\alpha+\delta)}\); for \(n>N\), use \(B_n\le C\) and the exponential cutoff. All power comparisons follow by scaling each power in \(\psi\). Consequently the softened quadratic seam and the exact critical bulk-subtracted log determinant differ by only \(O(1)\), as needed.
