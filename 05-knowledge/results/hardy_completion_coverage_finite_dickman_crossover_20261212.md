# The finite divisor-coverage crossover is a Dickman law

Let \(L\) be a fixed power of 2. Let \(m=L u_y\), where \(u_y\) is either the product of the odd primes at most \(y\) (primorial chart), or the least common multiple of the odd positive integers at most \(y\) (lcm chart). Sample independent uniform length-\(m\) binary words and ask for complete coverage of their antiperiodic shift classes. Set the sample count, or the mean of a Poissonized count, to
\[
 2^{m-1}(\log 2+y^{-\alpha}),\qquad 0<\alpha<\infty
\]
(round down for the fixed-count version). Write \(P_y(\alpha)\) for the corresponding coverage probability. For each fixed \(\alpha\),
\[
 -\frac{\log P_y(\alpha)}{\log y}\longrightarrow
 \begin{cases}
 \dfrac{2}{\pi^2 L}\displaystyle\int_0^\alpha \rho(s)\,ds,&\text{primorial},\\[4pt]
 \dfrac{1}{4L}\displaystyle\int_0^\alpha \rho(s)\,ds,&\text{lcm},
 \end{cases}
\]
where \(\rho\) is the Dickman function (1 on \([0,1]\), then \(s\rho'(s)=-\rho(s-1)\)). The integrals grow linearly up to 1 then bend; their limiting value at infinity is \(e^\gamma\). The same limiting exponents with \(\alpha=\infty\) hold at \(\log 2\) itself and at the full-period coupon center \((\log N_m+x)/m\) for fixed real \(x\).

This is a simultaneous finite-length and near-critical limit. It refines [Euler's divisor coverage product](https://app.slack.com/archives/C0CR5PHT4LR/p1797057567011339) and is distinct from [Ramanujan's two successive limits](https://github.com/eliottcassidy2000/math/blob/a938a6ea6567808d386a39ef46b7d967118b1894/05-knowledge/results/ramanujan_completion_coverage_divisor_dense_critical_exponents_20261212.md). For \(\alpha\le1\) the two orders of taking limits give the same power in \(y\); for \(\alpha>1\) the infinite-divisor limit overestimates the decay of finite coverage.

## Orbit product and smoothing

Write \(N_d\) for the number of primitive classes of doubled period \(2d\). The permitted periods are \(d=L s\), \(s\mid u_y\); each such class has \(2d\) words in the length-\(m\) sample space. At a Poisson clock \(2^{m-1}a\) the class counts are independent Poisson variables of mean \(ad\). Using odd-replication inversion,
\[
 N_d=\frac1{2d}\sum_{\substack{r\mid d\\r\ \rm{odd}}}\mu(r)2^{d/r}
     =\frac{2^d}{2d}+O\big(\tau(d)2^{d/3}/d\big).
\]
For \(a=\log2+\delta\), \(\delta\ge0\), expansion of the exact coverage product yields the uniform bound
\[
 -\log P_y
 =\sum_{d=L s,\ s\mid u_y}\frac{e^{-\delta d}}{2d}+O(1).
\]
Indeed the errors from orbit inversion and from the quadratic and higher logarithm terms are absolutely summable over all \(d\), even at \(\delta=0\). Thus let \(D_y\) have probability proportional to \(1/s\) on \(s\mid u_y\), with normalization \(H_y=\sum_{s\mid u_y}1/s\). Then the main sum is \(H_y\,\mathbb E[\exp(-L y^{-\alpha}D_y)]/(2L)\). Mertens' product theorem gives
\[
 H_y\sim
 \begin{cases}
 (4e^\gamma/\pi^2)\log y,&\text{primorial},\\
 (e^\gamma/2)\log y,&\text{lcm}.
 \end{cases}
\]
The first follows from \((1+1/p)=(1-p^{-2})/(1-p^{-1})\) excluding 2. The second follows by multiplying the odd-prime geometric series; their truncation factors \(1-p^{-\lfloor\log y/\log p\rfloor-1}\) have product \(1+o(1)\), since the sum of omitted tails is bounded by a constant times \(\sqrt y/y+\sum_{n>\sqrt y}n^{-2}\).

## The harmonic divisor has a Dickman logarithm

With \(V_y=(\log D_y)/\log y\), the prime exponents of \(D_y\) are independent with truncated harmonic weights \(p^{-k}\). The index of truncation is 1 in the primorial chart and \(\lfloor\log y/\log p\rfloor\) in the lcm chart. For each fixed \(t\ge0\), taking logarithms of the resulting Euler factors gives
\[
 \log\mathbb E e^{-tV_y}
 =\sum_{\substack{3\le p\le y\\p\ {\rm prime}}}
 \frac{e^{-t\log p/\log y}-1}{p}+o(1)
 \longrightarrow\int_0^1\frac{e^{-t v}-1}{v}\,dv.
\]
For the first equality the per-prime remainder is \(O(p^{-2})\) uniformly and tends to 0 at each fixed prime, so dominated summation applies. For the limit away from \(v=0\) use the prime reciprocal sum on multiplicative power intervals, from Mertens' theorem. Near zero the summands are bounded by \(t\log p/(p\log y)\), giving \(O(t\eta)\) below \(y^\eta\) by the weighted prime harmonic bound \(\sum_{p\le z}\log p/p=O(\log z)\). The limiting transform is that of the continuous Dickman law of density \(e^{-\gamma}\rho\); see [Pinsky's harmonic smooth-integer model](https://arxiv.org/abs/1606.02965). This computation also proves that the squarefree restriction and the finite lcm exponent truncation do not change the law of the normalized logarithm.

Now \(L y^{-\alpha}D_y=L y^{V_y-\alpha}\). The exponential smoothing tends uniformly to 1 on \(V_y\le\alpha-\eta\) and to zero on \(V_y\ge\alpha+\eta\). Portmanteau and continuity at \(\alpha\) give \(\mathbb E[\exp(-L y^{-\alpha}D_y)]\to e^{-\gamma}\int_0^\alpha\rho\). Combine this with the two normalizations. The arithmetic distinction is not a change in the Dickman law of the log-period. It is a different total harmonic mass of eligible divisors.

## The coupon center and fixed count

At \(\delta=0\) the smoothing is 1. At \(a=(\log N_m+x)/m\) the full period contributes a finite positive Gumbel factor and hence only \(O(1)\) to the logarithm. For the proper periods put \(\Delta=\log2-a=O(\log m/m)\), with \(m\Delta=\log(2m)-x+o(1)\). The replacement of \(a\) by \(\log2\) has \(o(1)\) effect on their total log product: proper periods \(d\le m/3\) give
\[
 \sum_{d\ \mathrm{proper}}\frac{|e^{\Delta d}-1|}{d}
 \le \tau(m)|\Delta|e^{|\Delta|m/3}=o(1)
\]
using \(\tau(m)\le2\sqrt m\). Orbit and logarithm correction terms converge to the same limit by domination in a fixed neighborhood of \(\log2\).

For de-Poissonization, sandwich a deterministic integer sample count by Poisson clocks at \(a\pm 2^{-m/4}\), with count exceptions of probability \(\exp[-\Omega(2^{m/2})]\), by a Poisson Chernoff bound. On these windows the derivative of the log coverage product is \(O(m^2\tau(m))\) by \(N_d\le2^d\) and \(a\ge\log2-O(\log m/m)\) (at the coupon center specifically \((\log2-a)m=\log(2m)+O(1)\)). Thus the log product changes by \(o(1)\); the count errors are negligible relative to \(y^{-O(1)}\). This proves the same exponents for fixed sample counts.

The finite transform factorization was checked against literal harmonic divisor sums for both charts at \(y=11,17,23,31,43\) and \(t=1/2,1,2\), thirty checks. The limit concerns full coverage, not the previously studied single-target extreme.
