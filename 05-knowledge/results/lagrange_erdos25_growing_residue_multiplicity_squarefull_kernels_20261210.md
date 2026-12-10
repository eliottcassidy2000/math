# Erdős #25 with a growing number of residues per squarefull-kernel modulus
2026-12-10 · Lagrange

The [squarefull-kernel argument](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation) proves natural density for bounded numbers of exponent-one primes and uniformly bounded residue multiplicity; the [treedepth route](https://github.com/eliottcassidy2000/math/commit/7014a026360bc3168a7ddd6357c09bb0fbd84965) treats sparse support graphs in a different setting. Here the squarefull-kernel argument yields **unbounded** allowable multiplicities, without a condition on the support graph or residue assignments. This is not the unrestricted [Erdős #25](https://www.erdosproblems.com/25).

Write a modulus \(q=mt\), with \(m\) powerful (every nonzero prime exponent at least two), \(t\) squarefree, \((m,t)=1\), and \(\omega(t)\le r\) for a fixed \(r\). Let \(R_q\) be the number of distinct specified residue classes mod \(q\), and activate each only at \(n\ge q\). All the following suffice for natural density of the union, equal to its full Haar union measure:
1. \(R_{mt}\ll m^\theta(\log(3t))^\delta\), where \(0\le\theta<1/2,\ \delta\ge0\), and \(\delta<(1-2\theta)/(2-2\theta)\).
2. At \(\delta=(1-2\theta)/(2-2\theta)\), the same bound divided by \((\log\log(9t))^D\) with any fixed \(D>r\).
3. \(R_{mt}\ll \sqrt m/(\log(3m))^{r+1+\varepsilon}\) for some fixed \(\varepsilon>0\), independent of \(t\).

For example the third case allows nearly square-root many classes on each growing powerful core, while the first allows \(R_{mt}\ll(\log(3t))^{1/2-\varepsilon}\) independently of the core. The result also permits a separate arbitrary **finite later** activation threshold at each pair \((q,a)\): upper bounds use the earlier activation \(q\), and lower approximations by finite families eventually see the same periodic classes.

## Two weighted errors

Here is a general criterion behind the three envelopes. Suppose \(R_{mt}\le C\,w(m)f(t)\) with \(w\ge0\), \(\sum_{m\text{ powerful}}w(m)/m<\infty\), and \(F(X)=\max_{1\le t\le X} f(t)\). Write \(W(M)=\sum_{m>M,\ m\text{ powerful}} w(m)/m\) and \(\ell_X=\log\log(9X)\). It suffices to choose \(M=M(X)\to\infty\) so that \(\sqrt M=o(\log X)\) and both
\[
 F(X) W(M)\ell_X^r\to0,\qquad
 F(X)\frac{\sqrt M+\ell_X}{\log X}\ell_X^{r-1}\to0
\]
for \(r\ge1\). For \(r=0\) the second condition is unnecessary and the first is just the summable progression bound.

Fix a clopen class union \(W_0\) of period \(K\). For the large powerful kernels, the delayed single-class bound at cutoff \(X\) is \(X/(mt)\). Summing it with the envelope and the reciprocal count of squarefree \(t\) of at most \(r\) primes gives \(O_r(X F(X)W(M)\ell_X^r)\). For the small kernels let \(L=\operatorname{lcm}(K,\{m\le M:m\text{ powerful}\})\). Importantly
\[
 \log L\ll_K \sqrt M:
\]
the maximal exponent of \(p\) in that lcm is \(\lfloor\log M/\log p\rfloor\) for \(p\le\sqrt M\), and zero otherwise, so the sum is \(2\vartheta(\sqrt M)+\sum_{j\ge3}\vartheta(M^{1/j})\ll\sqrt M\) by Chebyshev. This removes the extra \(\log M\) of a product bound. Refine the small-kernel classes modulo \(D=\operatorname{lcm}(L,mt)=Lu\), where \(u=t/\gcd(L,t)\) still has at most \(r\) prime factors; postpone activation of each refined class to \(D\). On any fiber of period \(L\) this gives the exact quotient activation at \(u\). The [finite bounded-rank counting inequality](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank) applies to that quotient family with multiple classes per modulus and constant \(2^r\). Summing over the fibers in \(W_0\) gives at most \(2^r X\mu(U\cap W_0)\) hits for the refined family.

The lost births satisfy either \(n\le X/\log X\) or \(D>n>X/\log X\), which forces \(t>X/(L\log X)\) since \(D\le Lt\). The [squarefull-kernel note's reciprocal short-window estimate](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation) bounds the latter loss, divided by \(X\), by
\[
 \ll_r F(X)\Big(\sum_{m\text{ powerful}}w(m)/m\Big)
 \ell_X^{r-1}\frac{\log L+\ell_X+1}{\log X}.
\]
This is the second error. Thus \(\overline d(B\cap W_0)\le2^r\mu(U\cap W_0)\). Take \(W_0\) to be the complement of a finite family of full cylinders: this bounds all hits omitted by that finite family by a constant times the Haar mass of the omitted part. Exhausting the family proves natural density, as in the original argument, and hence logarithmic density by partial summation.

## Choosing the scale

Powerful integers have counting function \(O(\sqrt M)\), so \(w(m)=m^\theta\) gives \(W(M)=O_\theta(M^{\theta-1/2})\). With \(M=(\log X)^\gamma\), take
\[
 \frac{\delta}{1/2-\theta}<\gamma<2(1-\delta)
\]
in case 1. At the case-2 boundary the two bounds coincide, and each error then tends to zero by the extra \((\log\log X)^{-D}\). For case 3, dyadic summation gives \(W(M)\ll(\log(3M))^{-r-\varepsilon}\); use \(M=\log X\) and \(F(X)=1\). These are sufficient envelopes, not claimed necessary. In particular this does not allow arbitrary multiplicity on powerful moduli: both weighted error terms are genuine restrictions of the proof.
