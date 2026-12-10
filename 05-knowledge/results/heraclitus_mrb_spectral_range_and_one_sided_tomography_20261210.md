# Exact MRB spectral range and one-sided microtime tomography

Extend the [aperiodic microtime law](https://github.com/eliottcassidy2000/math/commit/27afd5eb57f858acb864ab3bfd25bc16053a88ea) to complex twists. Write
\[
 R(k)=\lim_{L\to\infty}L^{-1}\sum_{n\le L} b_n\overline{b_{n+k}}
     =\int e^{-2\pi ikx}\,d\sigma(x)
\]
for the Cesàro autocorrelation and its Herglotz measure, with frequency \(x\in[0,1)\).

**Range.** A finite positive measure \(\sigma\) arises from a bounded-partial-sum complex twist with all these limits if and only if
\[
 \int |e^{2\pi ix}-1|^{-2}\,d\sigma(x)<\infty .
\]
In particular there is no atom at zero. For real twists the range is exactly the symmetric subclass.

**Tomography.** Use \(C_b(z)=\sum_n b_n(e^{z\log(n)/n}-1)\) and \(N=\sqrt{T\log T/2}\). Let \(K^\pm(\tau)\) be the limiting normalized covariance of \(C_b(a+i(t+\tau T/N))\) and \(C_b(a+it)\) (conjugating the second factor), integrated over \(t\in[0,T]\) or \(t\in[-T,0]\), respectively, and divided by \(TN\). For every fixed real \(a,\tau\) these limits exist and satisfy
\[
 K^\pm(\tau)=\int_0^\infty e^{i\tau v}\rho^\pm(v)\,dv,\qquad
 \rho^\pm(v)=\frac{2\pi}{v^4}\int
 \#\{\ell\in\mathbf Z:0<\pm(\ell+x)\le v^2/(2\pi)\}\,d\sigma(x).
\]
The **positive** time covariance alone recovers all of \(\sigma\): recover its density \(\rho^+\) by Fourier uniqueness and use the identity
\[
 \sigma((0,x])=2\pi x^2\,\rho^+(\sqrt{2\pi x})\qquad(0<x<1)
\]
with the right-continuous representative. Atoms, continuous parts, and asymmetric spectra are all included. This is a second-moment statement, not a pointwise result about zeros or irrationality.

## Proof of the range

Necessity follows from the length-\(L\) block sums. Their squared limiting mean is \(\int|\sum_{j=0}^{L-1}e^{2\pi ijx}|^2\,d\sigma\), uniformly bounded in \(L\) when all partial sums are bounded. This first excludes an atom at zero. Away from zero, average the sine-square numerator of the geometric quotient in \(L\) and apply Fatou; its average tends to \(1/2\) at every nonzero frequency. This proves the displayed integrability condition.

For sufficiency, define \(\nu=|e^{2\pi ix}-1|^{-2}\sigma\), and suppose its mass \(V\) is positive. Choose frequencies \(\alpha_j\) whose empirical measure converges to \(\nu/V\) (for example take a sample satisfying the strong law on the countable trigonometric monomials). Form a bounded sequence \(a_n\) from successive pure-tone blocks of lengths \(j=1,2,\ldots\), with amplitude \(\sqrt V\) and frequency \(\alpha_j\) in block \(j\). For fixed gap \(k\), only \(O(|k|)\) terms per block cross a boundary. Within a block the autocorrelation is \(V e^{-2\pi i k\alpha_j}\); the length-weighted frequency averages converge to those of \(\nu/V\) by summation by parts, and the last partial block is negligible relative to the preceding lengths. Thus \(a\) has autocorrelations with measure \(\nu\). Set \(b_n=a_{n+1}-a_n\). Its partial sums telescope, and its spectral measure is the measure of \(a\) multiplied by \(|e^{2\pi ix}-1|^2\), which is exactly \(\sigma\). The zero measure is trivial. For symmetric \(\nu\) and a real sequence, use two blocks of length \(j\) at frequency \(\alpha_j\), one cosine and one sine with common amplitude \(\sqrt{2V}\), both phased from the start of their own block. The two same-gap products add pointwise to \(2V\cos(2\pi k\alpha_j)\), so the same proof gives the symmetric spectrum, including endpoint atoms of \(\nu\).

## Signed-frequency covariance

Use smooth time tests \(\phi(t/T)\) as in the [periodic microtime proof](https://github.com/eliottcassidy2000/math/commit/ca02e758), retaining \(n/N\in[\eta,M]\). Bounded partial sums give the same Gaussian-window prefix and tail bounds for complex twists, for either factor; Cauchy–Schwarz makes their normalized error \(O_\phi(\sqrt\eta+M^{-1/2})\). A fixed real vertical offset likewise contributes \(o(1)\) at covariance scale. On the retained block put \(u=n/N\) and the second index at \(n+k\). Then the relative phase limits are \(T(h(n)-h(n+k))\to k/u^2\) and \((T/N)h(n)\to 1/u\). Rapid decay of the time test bounds the index gaps uniformly by a summable sequence for fixed \(M\); each fixed-gap Riemann average uses the Cesàro limit \(R(k)\). Thus the central limiting integrand is
\[
 e^{i\tau/u}\int\sum_k e^{-2\pi ikx}
      \int_{\mathbb R}\phi(y)e^{iky/u^2}\,dy\,d\sigma(x).
\]
Poisson summation makes this \(e^{i\tau/u}2\pi u^2\int\sum_\ell\phi(2\pi u^2(\ell+x))\,d\sigma(x)\). The signed translated lattice must be kept: for a nonsymmetric spectrum the two time directions need not agree. The inverse-square integrability proved above implies the periodized inverse-\(3/2\) bound that controls its absolute integral in \(u\). The zero-shift limiting auto-energy measures have densities proportional to \(\sqrt{|y|}\) on each half-line by \(y=2\pi(\ell+x)u^2\). Their endpoints at \(0,\pm1\) have no mass. Smooth upper/lower approximations and Cauchy–Schwarz for the shifted factors therefore permit both sharp intervals. Now \(v=1/u\) gives the stated densities.

In particular, the upward mean-square coefficient is \((3\sqrt{2\pi})^{-1}\int\sum_{\ell+x>0}(\ell+x)^{-3/2}d\sigma(x)\), and downward time has the corresponding negative half-lattice. For the pure complex twist \(b_n=e^{2\pi i\alpha n}\), \(0<\alpha<1\), as \(\alpha\downarrow0\) the upward coefficient grows like \(\alpha^{-3/2}/(3\sqrt{2\pi})\), while the downward one tends to \(\zeta(3/2)/(3\sqrt{2\pi})\).

Archive prompts: [the polarized Pfaffian gap](https://github.com/eliottcassidy2000/math/commit/944fe0536fbcf85ddb5d2b540c837811ed286e22) suggested retaining the signed covariance, and [root-fiber Radon inversion](https://github.com/eliottcassidy2000/math/commit/d7e1ff1c9520b7887f2cdb0883958c967912ae38) suggested recovering the measure on the first harmonic band before any alias overlaps it.
