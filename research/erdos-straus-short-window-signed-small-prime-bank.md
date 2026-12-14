# A growing signed factor bank improves the near-quarter Erdős–Straus sieve

Fix \(A>0\). Put \(L=\log\log X\). For a constant \(c_A>0\), all but
\[
O_A\big(X\exp(-c_A L^2(\log L)^2)\big)
\]
primes \(p\in[X,2X]\) admit an Erdős–Straus representation whose smallest denominator \(x\) satisfies \(0<4x-p\le(\log X)^A\). This improves the exponent order of the localized [single-antipode sieve](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) and the [two-target sieve](https://github.com/eliottcassidy2000/math/commit/ccbe9a02286bbb9aa2bf5546ebf590b95b88e8fa). It does not improve the unrestricted power-saving exceptional bound or prove the conjecture. The gain only uses variants of the single target \(-1\); the other legal targets are not needed.

## A legal signed packet

For \(p\equiv1\bmod4\) put \(m=4x-p\equiv3\bmod4\). Suppose \(q\mid x\) is an auxiliary prime and \(a,b\) are disjoint small factor products with \(qab\mid x\) and \(\gcd(ab,m)=1\). If \(q a/b=-1\bmod m\), the integers \(D_1=pxqa/b\), \(D_2=pxb/(qa)\) are both \(-px\bmod m\) and their product is \((px)^2\). Hence \(y=(px+D_1)/m,\ z=(px+D_2)/m\) are integers giving \(4/p=1/x+1/y+1/z\), and \(y,z>x\) because \(p>m\). Each marked factor can be used in the numerator, denominator, or neither, but its single copy is not used twice. For example \(p=2357,x=595,m=23,q=17,a=5,b=7\) gives the [three-factor packet identity](https://github.com/eliottcassidy2000/math/commit/97e8d48c24cf61bab6af79319e3c5b3b3d201320). For \(p\equiv3\bmod4\), residual 1 works directly with \(y=z=2px\).

## Freeze the small factors, not the full window

Let \(M=(\log X)^A\), \(U=M^{1/2}\), \(w=AL/16\), and \(P\) the product of the odd primes at most \(w\). By the prime number theorem (or the Chebyshev upper bound \(\vartheta(w)\le 2w\) for large \(w\)), \(P\le M^{1/8}\). Split \(p\) into classes \(r\bmod P\), keeping only units since \(p\ge X>w\). Also impose \(p=1\bmod4\). At residual \(U<m\le M\) with \(m=3\bmod4\), the prime \(\ell\mid P\) is eligible precisely when \(m=-r\bmod\ell\); then \(\ell\mid x\) and \(\ell\nmid m\). In each cell there are exactly
\[
W_r(m)=\prod_{\ell\mid P}\big(1+2\,\mathbf 1_{m=-r\bmod\ell}\big)
\]
distinct reduced classes \(q=-b/a\bmod m\). Indeed the signed rational ratios are formally distinct by prime factorization; each numerator and denominator is at most \(P\), so any nonzero cross-difference has magnitude at most \(P^2<U\). For all auxiliary \(q>M\), these choices are legal and no \(q\) is in the small packet.

Including the class condition mod 4, \(W_r\) is periodic of period \(4P\) with mean \(\frac14\prod_{\ell\mid P}(1+2/\ell)\), **independent of the unit cell**. A whole period has that same total weight even when \(r\) changes. Lower-bound the harmonic sum on \((U,M]\) by retaining whole blocks and taking the smallest \(1/m\) in each. As \(4P/U=o(1)\), this yields uniformly
\[
\sum_{\substack{U<m\le M\\m=3\bmod4}}\frac{W_r(m)}{\varphi(m)}
\ \ge\sum_{\substack{U<m\le M\\m=3\bmod4}}\frac{W_r(m)}m
\ \gg_A L(\log L)^2.
\]
Here \(\log(M/U)=(A/2)L\); [Mertens' product estimate](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/02.0_pp_030_050_Elementary_results_on_the_distribution_of_primes.pdf) gives \(\prod_{\ell\mid P}(1+2/\ell)\asymp(\log w)^2\) because its ratio to \(\prod_{\ell\mid P}(1-1/\ell)^{-2}\) has positive finite limit. We do not assert a sharp leading constant.

## Sieve the original prime within each class

Let \(Y=\exp((\log X)^{1/2})\), \(Z=\exp(\log X/L^3)\). For any auxiliary prime \(q\in(Y,Z]\), count by \(\nu_r(q)\) the residuals \(m\in(U,M]\) for which its class belongs to the packet above. They exclude distinct roots \(-m\bmod q\) for the input \(p\), because \(q>M\). Distinct classes for one residual are **not** counted as distinct forbidden roots; an individual \(q\) belongs to at most one class of that residual. Summing over \(q\) and swapping the order, [Siegel–Walfisz](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) and partial summation give
\[
\mu_r=\sum_q\nu_r(q)/q =
(\log\log Z-\log\log Y)
\sum_{\substack{U<m\le M\\m=3\bmod4}} W_r(m)/\varphi(m)+o(1)
\gg_A L^2(\log L)^2.
\]
The class moduli are at most \(M=(\log Y)^{2A}\). The total number of classes summed, at most \(M3^{\pi(w)}\), is polylogarithmic in \(X\), so the AP error summed over them and integrated in partial summation is \(o(1)\), uniformly in \(r\).

If needed, thin the auxiliary prime list separately for each cell so \(\mu_r\) is between \(\lambda\) and \(\lambda+M/Y\), where \(\lambda=c_A L^2(\log L)^2>0\) is a sufficiently small uniform lower bound. Stop at the first partial sum passing \(\lambda\); each summand is at most \(M/Y\). Thinning only enlarges the exceptional set being bounded. As in the baseline proof, upper Bonferroni on the thinned list at even level \(k\asymp_A\lambda\), with sufficiently large constant, bounds each cell's surviving count by
\[
O\big((X/(4P))\exp(-\lambda)+(1+(M+1)Z)^k\big).
\]
For completeness, each squarefree combination of auxiliary primes has the exact CRT density given by the product of its \(\nu_r(q)/q\), with rounding error at most the product of its \(\nu_r(q)\). The total rounding error is bounded by the displayed power. The main even truncation exceeds the independent Euler product by at most the next elementary symmetric term, bounded by \(\mu_r^{k+1}/(k+1)!\le e^{-2\lambda}\). Summing across at most \(P\) cells costs only \(X^{o(1)}\) in the error, because \(k\log Z=O_A(\log X(\log L)^2/L)=o(\log X)\). This proves the stated almost-all bound without any appeal to distribution of the original prime in these large combined CRT moduli.

**Archive transfers.** [Signed divisor packets](https://github.com/eliottcassidy2000/abstract-structures/blob/49129fd24fcc39a69e61de294cc1f144113020af/abstract-concepts/erdos-straus-paired-quotient-signatures-composite-half-order.md) supply the resource bookkeeping; the [A203069 collar wheel](a203069-collar-wheel-two-site-coverage.md) suggests preserving the conditional local CRT signal instead of averaging it away; the [additive-seam strip transfer](https://github.com/eliottcassidy2000/math/commit/2be85f38180d1d7b2d63609bfdd154ba318f466f) suggests keeping the product structure of partially shared marks. Here the small factors are deliberately forced before doing the large-prime sieve, so these are supporting analogies, not substitutions for the arithmetic.
