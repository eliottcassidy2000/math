# The four-tetrahedron singular-series tail at prime-cutoff resolution

2026-12-10 · Lagrange

**PROVED.** Let \(\mathcal S=\prod_p\sigma_p(U_p)\) be the independent Haar model for the four-tetrahedron singular series, and let \(C=e^{2\gamma}\prod_p(1-1/p)^2M_p\), \(M_p=\max\sigma_p\), using either fixed convention at 2. Then
\[
 \log\Pr(\mathcal S>C(\log y)^2)=-(1+o(1))y\qquad(y\to\infty).
\]
The same asymptotic holds for the proportion of integers \(N\in(X,2X]\) with \(S(N)>C(\log y)^2\), uniformly for \(y\to\infty\) with \(y\le(1-\epsilon)\log X\), for each fixed \(\epsilon>0\). This resolves one scale beyond the [double-log tail](pollock_four_singular_series_doubly_exponential_tail_20261210.md); the cutoff is now measured to a relative \(1+o(1)\) in \(y\), not in \(\log y\). This concerns the local coefficient, not the four-term representation count.

The mechanism is the cutoff moment method familiar from [Weingartner's totient distribution](https://www.ams.org/journals/proc/2007-135-09/S0002-9939-07-08771-0/S0002-9939-07-08771-0.pdf). The new local input is a \(\log\sigma_p\) bias of \(2/p\) at the zero digit, with summable error off it, not an identity of the tetrahedral factors with totient factors. The [elliptic tail](pollock_four_zero_rail_elliptic_cauchy_20261210.md) identifies the infinite tail of the same record constant.

## Moment bound at the correct tilt

Use the uniform local estimates of the double-log note:
\[
 \log \sigma_p(u)=2\,1_{p\mid u}/p+O(p^{-3/2}),\qquad
 \log M_p=2/p+O(p^{-3/2}).
\]
The strong Mertens product estimate (also used in the cited totient argument) and the \(O(p^{-3/2})\) convergence give
\[
 \log\prod_{p\le y}M_p=\log\big(C(\log y)^2\big)+o(1/\log y).
\]
Take \(s=y\log y/2\) and \(z=(\log y)^4\). Cap factors through \(z\) by their maxima. For larger primes retain only \(2B_p/p\) in the logarithm. The discarded summable error, multiplied by \(s\), is \(O(sz^{-1/2})=o(y)\). Thus
\[
 \log\mathbb E\mathcal S^s
 \le s\sum_{p\le z}\log M_p+
 \sum_{p>z}\log\bigl(1+(e^{2s/p}-1)/p\bigr)+o(y).
\]
This bound also holds for the integer average, with \(O(1)\) added: expand the nonnegative product in the divisibility bits. For every squarefree \(d\le2X\), its averaged indicator on \((X,2X]\) is at most \(O(1/d)\) with one absolute implied constant; for \(d>2X\) it is zero. Accordingly the expansion is bounded by a constant times the independent product.

For \(z<p\le y\),
\[
 \log(1+(e^{2s/p}-1)/p)=2s/p-\log p+O(1),
\]
because \(pe^{-2s/p}\le1\). Replacing \(2/p\) by \(\log M_p\) here again costs \(o(y)\); the \(-\log p\) terms sum to \(-y+o(y)\) by the prime number theorem. For \(y<p\le2y\) the logarithm is at most \(\log 2\), so their total is \(o(y)\). For \(p>2y\), bound \(e^{2s/p}-1\le(2s/p)\sqrt y\) and sum \(p^{-2}\), for another \(o(y)\). Consequently
\[
 \log\mathbb E\mathcal S^s
 \le s\log\big(C(\log y)^2\big)-y+o(y).
\]
Markov proves the desired upper bound in both settings, with the factor \(2/p\) responsible for the saddle tilt \(y\log y/2\).

## Divisibility through a slightly higher cutoff

Fix \(\delta>0\), set \(Y=(1+\delta)y\), and impose \(p\mid U_p\) for \(z<p\le Y\). The logarithmic loss versus the maximal product on these primes is \(O(z^{-1/2})=o(1/\log y)\); the worst possible log tail beyond \(Y\) is \(O(Y^{-1/2})\). For \(p\le z\), choose congruence balls at maximizers with total log loss \(O((\log y)^{-2})\). Their combined log cost is \(o(y)\): the [uniform geometric conductor bound](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md) gives log error \(O(p^{-j})\) in a depth-\(j\) ball for \(p\ge5\), with uniformly positive factors; at 2 and 3 the factor is finite-digit. It suffices to take \(p^{-j}\le z^{-1}(\log y)^{-2}\), whose summed \(j\log p\) is polynomial in \(\log y\).

The maximal product through \(Y\) is above the threshold on the logarithmic scale by \(2\log(1+\delta)/\log y+o(1/\log y)\), exceeding all those losses. The event therefore forces the desired value and costs \(\exp[-(1+\delta)y+o(y)]\). For integers it is one CRT class of log modulus \((1+\delta)y+o(y)\). For \(y\le(1-\epsilon)\log X\), first take \(\delta\) small enough in terms of \(\epsilon\), so the modulus stays below a fixed power of \(X\) strictly smaller than one. The class then has the same proportion to relative \(1+o(1)\). Sending \(\delta\) to zero completes the asymptotic.

The natural next question is the transition at \(y\sim\log X\). There the CRT period itself approaches the sampling interval, so the finite-window lower bound would require more than the limiting Euler-product law.

## The constant term in high moments

The moment upper bound is an equality to its displayed precision. For the lower bound use the same congruence-ball and divisibility construction with \(Y=y\) rather than \((1+\delta)y\). The event has log probability \(-y+o(y)\) and log value at least \(\log(C(\log y)^2)-o(1/\log y)\), sufficient after raising to \(s=y\log y/2\). Thus, defining \(y\log y=2s\),
\[
 \log\mathbb E\mathcal S^s=s\log(C(\log y)^2)-y+o(y),\qquad
 \sqrt{\|\mathcal S\|_s/C}
   =\log s-\log\log s+\log 2-1+o(1).
\]
Here \(\|\mathcal S\|_s=(\mathbb E\mathcal S^s)^{1/s}\). The \(\log 2\) comes from the local bias coefficient and the \(-1\) from paying the prime divisibility cost. The same moment expansion applies to the finite integer average whenever this \(y\) remains a fixed proportion below \(\log X\).
