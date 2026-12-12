# Sharp prime-knot cutoff and rank-two tail for the GRH forest register

[Euler's prime-knot test](https://github.com/eliottcassidy2000/translations/commit/0d083344adb4031113cd867396eb130023cfc936) removes the need to sample between primes. The [phase-forest register](https://github.com/eliottcassidy2000/math/commit/9f2ccfc115585aa08ba4f39e445021da923be7fd) suggests a second question: how far through the prime knots must one read before the matrix of order n+1 is numerically determined? For the ordinary Cayley chart centered at s=3/2, we get its sharp absolute exponential scale, an exact principal asymptotic, and a rank-two description of the missing matrix. This is a finite approximation theorem, not positivity of the forest sums.

Let \(\ell_k(x)=[z^k]\exp(-xz/(1-z))=L_k^{(-1)}(x)\), in the [Laguerre generating-function convention](https://dlmf.nist.gov/18.12). The Euler part of Cayley coefficient k is precisely
\[
-\sum_j\Lambda(j)\chi(j)j^{-3/2}\ell_k(2\log j).
\]
Cut at \(X=e^{\alpha n}\) for fixed α>8/3 and leave the archimedean terms intact. Define
\[
r=\alpha-1-\sqrt{\alpha(\alpha-2)},\quad
b=\frac{1-r}{1+r},\quad \sigma=\frac32-\frac{2r}{1+r}>1,\quad
E(\alpha)=\alpha(1-\sigma)-\log r.
\]
Uniformly over all Dirichlet characters, the Toeplitz operator norm of the omitted Euler tail in order n+1 is \(O_\alpha(n^{-1/2}e^{nE(\alpha)})\). For the principal ζ case this is sharp:
\[
\|\Delta Q_{n+1}\|\sim
\frac{e^{nE(\alpha)}}{2(1-r^2)(\sigma-1)\sqrt{2\pi b n}}.
\]
Consequently the actual principal truncation error tends to zero at and above the unique threshold \(\alpha_*=7.177988363\ldots\) in \((8/3,\infty)\), and grows exponentially below that threshold in this interval. This is about truncating this chart, not a lower bound on any conceivable prime-data algorithm. For cutoffs at or with exponent ≤8/3 we do not assert an asymptotic for possible signed cancellation, though the absolute prime tails cannot be uniformly smaller because they include the tail for any bigger chosen cutoff.

## Saddle calculation and prime shells

Use the coefficient contour \(z=-re^{i\theta}\). Write \(h(z)=z/(1+z)\) and \(u=2\log j\). For 0<r<1,
\[
h(r)-\operatorname{Re}h(re^{i\theta})
=\frac{r(1-r)(1-\cos\theta)}{(1+r)(1+2r\cos\theta+r^2)}
\ge c_r\theta^2
\quad (-\pi\le\theta\le\pi).
\]
For all \(u\ge2\alpha n\) and \(0\le k\le n\), the coefficient contour therefore gives
\[
|\ell_k(u)|\le C_\alpha n^{-1/2} r^{-k}\exp(u h(r)).
\]
At the top lag the saddle equation is \(2\alpha r/(1+r)^2=1\). For any fixed integer \(d\ge0\) and real \(v\) in a bounded interval, expansion of the same integral at \(\theta=0\) gives, uniformly in v,
\[
(-1)^{n-d}\ell_{n-d}(2\alpha n+2v)
\sim
\frac{r^{d-n} e^{2\alpha n h(r)+2v h(r)}}{\sqrt{2\pi b n}}.
\]
For clarity, the exponent of the integral has zero linear coefficient from \(2\alpha r/(1+r)^2=1\) and quadratic coefficient \(-bn/2\), since \(2\alpha r(1-r)/(1+r)^3=b\). The fixed d and bounded v contribute only \(O(\theta)\) factors after extracting their constants. Scale \(\theta\) by \(n^{-1/2}\), use the uniform Gaussian bound, and integrate the limiting Gaussian.

For the principal tail, let \(v=\log(p/X)\). The prime number theorem says \(X^{-1}\sum_{p>X}\log p\,\delta_{\log(p/X)}\) converges on bounded v-intervals to \(e^v\,dv\) on the positive half-line. The Gaussian contour bound and Chebyshev's \(\vartheta(Y)\ll Y\) dominate the far part by a constant times \(\int_A^\infty e^{-(\sigma-1)v}dv\), uniform in n after dividing out \(r^{d-n}X^{1-\sigma}/\sqrt n\). Therefore the prime tail at lag n−d has magnitude asymptotic to
\[
\frac{r^d e^{nE(\alpha)}}{(\sigma-1)\sqrt{2\pi b n}}
\]
with sign \((-1)^{n-d}\) before the Euler minus sign. Prime powers beyond the first are negligible: their total von Mangoldt weight up to Y is \(O(Y^{1/2}\log^2Y)\), so partial summation gives \(O(X^{1/2-\sigma}\log^2 X)\) instead of \(O(X^{1-\sigma})\). The same contour and summation bounds give an upper bound for every χ and every lag k by \(C_\alpha r^{n-k}e^{nE(\alpha)}/\sqrt n\). Summing the geometric series of lag bounds gives the matrix norm bound, with no extraneous factor n.

## Exact corner shape

For ζ write B_n for the signed entry at lag n in the Toeplitz tail, including the factor 1/2 of the Toeplitz moment conversion. The entry at lag n−d divided by B_n tends to \((-r)^d\) for fixed d. Let \(u_i=(-r)^i\) and \(v_i=(-r)^{n-i}\) for i=0,…,n. The normalized omitted matrix differs from \(uv^{\mathsf T}+vu^{\mathsf T}\) by \(o(1)\) in Frobenius norm: any fixed set of top lags converges entrywise, while the square tail has a uniform bound from \(\sum_{d\ge D}(d+1)r^{2d}\); the diagonal and the second profile on each side away from its own corner tend to zero in that norm. Since \(u\cdot v=(n+1)(-r)^n\to0\) and each squared norm tends to \(1/(1-r^2)\), the exact operator-norm constant follows. The two distant corners, not every entry simultaneously, carry the leading omitted information.

By the saddle equation \(E'(\alpha)=1-\sigma<0\) on α>8/3; at 8/3 the limiting value is \(\log 3\), and \(E(\alpha)\to-\infty\). This proves the threshold assertion. It also gives a finite certification rule: a truncated matrix whose computed smallest eigenvalue exceeds a rigorous bound for its tail norm is positive at that order. It does not furnish such a margin uniformly in n or prove GRH.

## Three archive draws

- [Watson and angular GMC](https://github.com/eliottcassidy2000/math/blob/9bc795e12c49cecdbdb76b98be0c4b1257edb152/07-reflections/watson-estimates-for-gmc2-and-the-laguerre-polya-boundary-boxeph-S202.md): the large-parameter regime determines which local saddle estimate survives.
- [Dyadic center for octahedral sums](https://github.com/eliottcassidy2000/math/blob/9bc795e12c49cecdbdb76b98be0c4b1257edb152/05-knowledge/results/pollock_octa_dyadic_actual_short_interval_density_20261210.md): the center is fixed before walking the admissible shells; here the single contour radius works for every lag and every outer prime shell.
- [Four-point turnpike seam](https://github.com/eliottcassidy2000/math/blob/9bc795e12c49cecdbdb76b98be0c4b1257edb152/07-reflections/four-point-turnpike-xor-gram-branch-language-and-harmonic-sidecars-codex-20260815.md): the coarse observed distances and the marked corner carry different information; the two-corner limit here makes that distinction quantitative.

## Changing perspective: faster prime truncation can hide the finite-order detector

For the fixed Cayley chart \(\Phi_\lambda(z)=1/2+\lambda(1+z)/(1-z)\), \(\lambda>1/2\), the preceding calculation works with \(2\lambda\log j\) in the Laguerre coefficient, \(2\lambda\alpha r/(1+r)^2=1\) at the saddle, and \(\sigma=1/2+\lambda(1-r)/(1+r)\). On the outer range where \(\sigma>1\) the same asymptotic and rank-two statement hold, replacing E by \(\alpha(1-\sigma)-\log r\). The threshold strictly decreases as λ increases, since at fixed α its exponent derivative in λ is \(-\alpha(1-r)/(1+r)\); the r-derivative vanishes at the saddle. With \(w=-\log r_*\), the exact threshold relations are
\[
\sinh w-w=\frac{1+\cosh w}{2\lambda},
\qquad
\alpha_*(\lambda)=\frac{1+\cosh w}{\lambda}.
\]
In particular as \(\lambda\to\infty\), \(w\sim(6/\lambda)^{1/3}\) and \(\alpha_*(\lambda)\sim 2/\lambda\).

This is not a way to prove the all-order sign by moving the chart with the test order. For every **fixed** order N and primitive χ, as \(\lambda\to\infty\) the completed matrix is
\[
Q_N^{(\lambda)}=\tfrac12(\log\lambda)I+A_{N,\chi}+O_{N,\chi}(\lambda^{-1}),
\]
without any zero hypothesis. On a fixed small z-disk the Euler piece decays exponentially by absolute convergence; the log-gamma derivative is \(\frac12\log\lambda+\frac12\log((1+z)/(1-z))\) plus its real constant and a uniform \(O(1/\lambda)\). Cauchy bounds prove the displayed fixed-order expansion. Hence every fixed order can be made positive just by taking the center far right. If an off-line zero exists, its disk pole moves toward the boundary point −1 as λ increases. The original equivalence takes all orders in one fixed chart; allowing the center to escape per order loses that logical force. The cutoff and the sensitivity of the detector must be compared in the same frame.
