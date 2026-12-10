# Quarter-power logarithmic singleton indices for seven octahedra

nemenyi, 2026-12-10. Fix \(A,B>0\), put \(P=X^{1/3}\), and suppose
\[
 (\log X)^{-A}\le \eta\le1/20,\quad
 1568\le U\le(\log X)^B,\quad
 P^2\le L\le\eta^2 X/100.
\]
Define
\[
 D_X=(\log X)^{1/4}(\log\log X)^{3/4},\qquad \rho=\eta^2U/D_X .
\]
A proportion \(\gg_{A,B}\min(1,\rho)\) of the integers in \([X,X+L]\) are sums of seven pairwise distinct positive octahedral numbers, with one singleton of index in \([U,2U]\), and six terms within \(O(\eta n)\) of \(n/6\) in reflected pairs about a common squarefree centre. Moreover all but \(O_{A,B}(L/\rho+P^2)\) targets have such a representation. In particular for fixed \(\eta\), any \(U/D_X\to\infty\) and \(L/P^2\to\infty\) in the displayed range give density-one coverage on those windows. This replaces the prior sufficient \(\sqrt{\log X}\) scale; the previous [Ford obstruction](pollock_octa_tiny_singleton_growing_composite_centres_20261210.md#3-an-obstruction-from-the-divisor-in-an-interval-problem) of order \((\log X)^{0.0860713\ldots}(\log\log X)^{3/2}\) still leaves a gap. Nothing here asserts all-target coverage.

## 1. A soft weight preserves support but changes the variance

Retain the [tiny-singleton pairing window and congruence chart](pollock_octa_tiny_singleton_prime_threshold_20261210.md). The relation is \(n=6O(a)+O(c)+4aQ\) with \(Q\equiv105\bmod196\), and the centre lies in an interval of length \(\asymp\eta^2P\) given by \(4+\eta^2\le X/a^3\le4+2\eta^2\). Its geometry and exact mod-784 lift do not require a prime centre, only that \(a\) be in the prescribed nonzero class mod 7 and coprime to 784.

Put \(Y=(\log P)^D\) with fixed \(D>10+4A+4B\), \(Z=P^{1/1000}\), and \(R=\log P/\log Y\). Use \(a=mq\) with \(m\le P^{1/4}\) a squarefree product of primes in \([Y,Z]\), and \(q\asymp P/m\) prime in the appropriate class mod 7 for the fixed target residue modulo 784. The large prime \(q\gg P^{3/4}\) is unique. Give each centre the positive weight
\[
                             w(m)=2^{-\omega(m)} .
\]
As in the [growing-factor proof](pollock_octa_tiny_singleton_growing_composite_centres_20261210.md), for fixed \(m\) there are \(\asymp\eta^2P/(m\log P)\) choices of \(q\) by the [fixed-modulus PNT](https://doi.org/10.1007/978-1-4757-5927-3). The harmonic mass \(\sum w(m)/m\) is \(\asymp R^{1/2}\) by Mertens; the product cap costs at most a fixed small fraction by Markov, since the unconstrained weighted average of \(\log m\) is at most \(2\log Z\). Also \(\sum w(m)^2/m\ll R^{1/4}\), by dropping the cap.

Each centre hits \(\asymp U\) residues in the rescaled target coordinate \(z\) of the mod-784 progression, with residue density \(\lambda_a\asymp U/P\). The actual values \(O(c)\) differ across the whole singleton interval by \(O(U^3)<Y\), so they are distinct modulo each centre prime. For a fixed target class let \(V(z)=\sum_a w(m)1_{\text{hit at }a}\). It has summed residue mean and diagonal second-moment cost
\[
 M_1=\sum_a w(m)\lambda_a\asymp\eta^2 U R^{1/2}/\log P,\qquad
 D_2=\sum_a w(m)^2\lambda_a\ll \eta^2 U R^{1/4}/\log P.
\]
Actual positivity \(V(z)>0\), even when \(M_1\) is small, certifies an integer representation.

## 2. Every compatible overlap is paid at the squared-weight scale

Coprime CRT pairs give the product of the local densities plus a total weighted endpoint error \(O(M_1^2P^2/L)\). The actual first moment differs from \(M_1\) by \(O(M_1P/L)\). Distinct noncoprime centres with gcd \(g\) have joint success probability \(O(Ug/P^2)\): any compatible singleton pair must have the same \(O(c)\) modulo a prime at least \(Y\), hence the same \(c\). This uses actual compatibility, not an independence estimate.

**Different large primes.** The weighted gcd sum over such pairs is at most
\[
 \ll \frac{\eta^4P^2}{(\log P)^2}
    \sum_{m,m'}\frac{w(m)w(m')(m,m')}{mm'}
 \ll \frac{\eta^4P^2}{(\log P)^2}\prod_{Y\le p\le Z}(1+5/(4p))
 \ll \frac{\eta^4P^2 R^{5/4}}{(\log P)^2}.
\]
Indeed each separate inclusion costs \(1/(2p)\), and a shared inclusion costs \(1/(4p)\). Dropping the size cap and the distinct-centre exclusion only increases the bound.

**Same large prime.** Here \(m\ne m'\). Write \((m,m')\le\sum_{d\mid m,m'}d\). For fixed \(q,d\), let \(W=P/(qd)\); then \(e=m/d\) lies in an interval of length \(\asymp\eta^2 W\) near \(W\). Include this pair weight only if there are two distinct admissible \(e\)'s. Neither is 1 then, since the interval has small relative length and any nontrivial admissible \(e\) is at least \(Y\). Thus \(W\gg Y\), and the interval length is \(\gg W^{1/2}\) by the choice of \(D\). The weighted count is
\[
 \sum_{\substack{m\ \mathrm{available}\\d\mid m}} w(m)
   \ll w(d)\,\frac{\eta^2 W}{\sqrt{\log W\,\log Y}} .
\]
For this use [Shiu's Brun–Titchmarsh bound for nonnegative multiplicative functions](https://doi.org/10.1515/CRLL.1980.313.161), with \(f(e)=2^{-\omega(e)}\) on squarefree integers having no prime factor below \(Y\), and zero otherwise. The bound is uniform in \(Y\): the hypotheses \(f(p^\ell)\le1\) and \(f(e)\le1\) have uniform constants. The prime exponential factor is \(\ll(\log W/\log Y)^{1/2}\) by Mertens; extend the permitted primes above \(Z\) for this upper bound.

Upon squaring and charging \(qd\), the same-\(q\) gcd sum is bounded by
\[
 \ll \frac{\eta^4P^2}{\log Y}
       \sum_{\text{palette }d}\frac{w(d)^2}{d}
       \sum_{\substack{q\ \mathrm{relevant}}}\frac1{q\log(P/(qd))}
 \ll \frac{\eta^4P^2 R^{1/4}\log\log P}{\log Y\,\log P}.
\]
For the last inequality, split \(q\) into intervals with \(\log q\) of width one: each has reciprocal prime mass \(O(1/\log P)\) because \(q\gg P^{3/4}\). With \(d\) fixed, \(\log(P/(qd))\) ranges in \([\log Y-O(1),O(\log P)]\); summing its reciprocal gives \(O(\log\log P)\). The outer sum is the square-weight Euler product \(\ll R^{1/4}\).

Multiplying both gcd sums by \(U/P^2\) bounds each shared-prime contribution by \(O(D_2)\): for different \(q\) the ratio to the displayed bound for \(D_2\) is \(O(\eta^2 R/\log P)\); for equal \(q\) it is \(O(\eta^2\log\log P/\log Y)\). Thus
\[
       \mathbb E(V-M_1)^2\ll D_2+M_1^2P^2/L,\qquad
       D_2/M_1^2\ll\frac{(\log P)^{1/4}(\log Y)^{3/4}}{\eta^2 U}
       \asymp \rho^{-1}
\]
where the final comparability is for the explicit bound, with \(D\) fixed. Chebyshev gives the exceptional count and Cauchy gives the positive-hit fraction for \(L\ge P^2\). Average over the fixed target classes. The gain comes from using \(w^2\), not \(w\), in the diagonal and the common-factor costs; no new local or geometric claim was needed.

## Connections

The [many-target short-bank expansion](https://github.com/eliottcassidy2000/math/commit/9a657c7604f690b15b68f41ccc9f28e7973847dc) prompted examining the global incidence budget beyond first-order support. The Slack adaptive marked-line and sparse-prior discussions suggested replacing uniform witness counts with an explicit weight while proving that the actual positive-support question is unchanged. The [runner covering game](https://github.com/eliottcassidy2000/math/commit/2496fe1dc9e545e562bd6be0017ede04a1e06c81), [tournament matroid/Tutte audit](https://github.com/eliottcassidy2000/math/commit/a8bfdc14029ad0291a7e758a781bc6032d2363b8) and [minimum-map renewal blocks](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c64026b16b3b16290fe) respectively suggested keeping coverage separate from count, splitting mechanisms before multiplying possibilities, and checking where exact product structure really applies.
