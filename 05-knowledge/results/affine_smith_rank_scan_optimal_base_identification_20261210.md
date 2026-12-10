# How many Gaussian Smith scans distinguish two large bases?

December 10, 2026. Kaczynski's [Hermite decoder](affine_smith_gaussian_rank_scan_hermite_decoder_20261210.md) says an entire noiseless rational-rank scan is equivalent to independent Gaussian modes, and no single scan determines the base with certainty. The sharp inverse statement is quantitative: in the large-base discrimination window the first Hermite mode alone is asymptotically optimal, despite the infinite number of recovered modes.

## Sharp number of scans

For a normalized scan write \(u=1/p\). Its independent real modes have variances
\[
 v_n(u)=\frac{1+u^n}{1-u^n},\qquad n\ge1.
\]
Consider \(m\) independently sampled scans, with equal prior odds between two bases \(p,q\); set \(v=1/q\) and \(h=|u-v|\). As \(p,q\to\infty\), if \(\sqrt m h\to\lambda\in[0,\infty]\), the optimum error probability tends to
\[
 \Phi(-\lambda/\sqrt2).
\]
The first Hermite mode in each scan is sufficient to attain this limit. In particular the threshold sample size is \((1/p-1/q)^{-2}\), i.e. \(p^2q^2/(p-q)^2\), not the inverse square of either individual distance to the base-free law. If a pair of primes remains at bounded separation as they grow this scale is of order \(p^4\), whereas fixed multiplicative separation requires order \(p^2\). No assertion about occurrence of prime pairs is needed.

## Why higher modes do not improve the limiting decision

Let \(\ell_n(s)=\log v_n(s)\). For \(s\le1/2\),
\[
 |\ell_n'(s)|=\frac{2n\,s^{n-1}}{1-s^{2n}}.
\]
The KL divergence between two centered normal laws with log-variance gap \(\delta\) is \((e^\delta-1-\delta)/2\). Thus the divergence from all coordinates \(n\ge2\), over \(m\) scans, is \(O(m h^2\max(u,v)^2)\), by summing squared derivative bounds. This use of infinite products is justified by monotone passage from finite-coordinate KL divergences, or directly by product Hellinger affinities. At finite \(\lambda\) the bound is \(o(1)\). Consequently replacing higher modes under one hypothesis by their identical distribution under the other changes the joint experiment by \(o(1)\) in total variation. The higher-mode tail may distinguish fixed bases given enough samples; it is not needed at the optimal large-base scale.

For the first mode take \(u<v\) and write \(\delta=\ell_1(v)-\ell_1(u)\sim2h\). Under \(u\), the log likelihood ratio of \(v\) to \(u\) is
\[
 -m\delta/2+(1-e^{-\delta})\chi_m^2/2.
\]
Under \(v\), replace the coefficient \(1-e^{-\delta}\) with \(e^\delta-1\). When \(0<\lambda<\infty\), the respective limits are \(N(-\lambda^2,2\lambda^2)\) and \(N(\lambda^2,2\lambda^2)\). The likelihood test at zero gives the claimed error. For \(\lambda=0\), the KL bound including the first mode tends to zero. For \(\lambda=\infty\), the threshold between the two variances separates their empirical second moments by \(\sqrt m h\to\infty\), so even first-mode error tends to zero.

For comparison, at any fixed distinct bases the exact \(s\)-Chernoff affinity of one full scan, for \(0\le s\le1\), is the convergent product
\[
 \prod_{n\ge1}
 \frac{v_n(u)^{(1-s)/2}v_n(v)^{s/2}}
 {\sqrt{(1-s)v_n(u)+s v_n(v)}}.
\]
Here the integrand convention is density at \(u\) to power \(s\) times density at \(v\) to power \(1-s\). This follows by elementary Gaussian integration; logarithms of factors are \(O((v_n(u)/v_n(v)-1)^2)\). It retains the tiny information in the Hermite tail rather than claiming exact finite-base sufficiency.
