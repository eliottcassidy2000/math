# The exact two-prime correction to a frozen totient tail

2026-12-10. [Euler's frozen-prefix comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796894323726469) uses that the probability of a crossing after imposing an empty prime band is \(o(1/\log x)\). [Parmenides's tilted local profile](https://app.slack.com/archives/C0CR5PHT4LR/p1796894364091019) uses it on fixed finite windows. The crossing probability actually has a universal second-order constant and a two-prime conditional shape.

Let prime \(p\) be selected independently with probability \(\pi_p=\theta/(p+\theta-1)\) for fixed \(\theta>0\); put \(a_p=-\log(1-1/p)\). Let \(T_{>P}=\sum_{p>P}a_p I_p\), and let \(L=\log x\). Uniformly for every cutoff \(P\le x\), as \(x\to\infty\),
\[
 \Pr(T_{>P}\le x^{-1})
 =\prod_{P<p\le x}(1-\pi_p)
   \left(1-\frac{\theta^2\zeta(2)}{2L^2}+o_\theta(L^{-2})\right).
\]
In particular the correction is \(-\theta^2\pi^2/(12L^2)\) relative to the exact empty-band probability. For \(P=x\) the product is empty. Conditional on the crossing in that case, the two largest scaled contributions, listed in random order, converge jointly to the probability law on \(0<u,v<1,\ u+v>1\) of density \(1/(\zeta(2)uv)\). The remaining scaled contributions sum to \(o_{\mathbb P}(1)\) under this conditional law.

## Proof

Every individual weight at \(p\le x\) is greater than \(1/x\). Thus the section probability factors *exactly* into the empty-band product and the probability of no crossing by the independent primes \(p>x\). It suffices to analyze their scaled jumps \(u_p=xa_p\). The at most two indices with \(p>x\) but \(u_p>1\) have total selection probability \(O_\theta(1/x)\); discard them at this cost.

We use two simple prime estimates. From the classical quantitative prime number theorem (already \(\vartheta(t)=t+O(t/\log^2 t)\) in [Dusart, Theorem 5.2](https://arxiv.org/abs/1002.0442) suffices), partial summation on \(p\asymp x\) gives
\[
 \sum_{u_p\in J}\pi_p\ll_\theta |J|/L+L^{-3}
\]
for any interval \(J\subset[1/3,1]\), including endpoints. Also \(L\sum_{p>x}\pi_p\delta_{u_p}\) converges against continuous tests supported in a compact subinterval of \((0,1]\) to \(\theta\,du/u\). Indeed \(p/x\) in each fixed interval has the usual PNT count and \(u_p=x/p+O(1/x)\) there. Finally partial summation using the upper prime count yields \(\sum_{u_p\le\epsilon}\pi_p u_p\ll_\theta \epsilon/L\) for \(0<\epsilon<1/2\).

Take \(\delta=L^{-3}\) and \(\epsilon=\delta/10\). The total selection rate for jumps \(u_p>\epsilon\) is \(\lambda=O_\theta(\log L/L)\), by partial summation in \(x<p\ll x/\epsilon\). Three or more such jumps have probability \(O(\lambda^3)=o(L^{-2})\). Let \(S\) be the sum of smaller jumps. By independence,
\[
 \log\mathbb E e^{tS}
 \le t e^{t\epsilon}\sum_{u_p\le\epsilon}\pi_p u_p
 =O_\theta(\log L/\sqrt L),
 \qquad t=\frac{\log L}{2\epsilon}.
\]
Therefore \(\Pr(S>\delta)=O_\theta(L^{-5})\). With one large jump, a crossing then requires \(u_p>1-\delta\), costing \(O_\theta(\delta/L+L^{-3})=o(L^{-2})\). With two large jumps, replacing the condition \(u_p+u_q+S>1\) by \(u_p+u_q>1\) loses only the boundary strip \(1-\delta<u_p+u_q\le1\). At least one jump in this strip is in \([1/3,1]\); conditional on the other jump, its allowable interval has length at most \(\delta\). The expected number of these pairs is \(O_\theta(\lambda(\delta/L+L^{-3}))=o(L^{-2})\). These estimates also show that all but the two leading jumps have sum at most \(\delta\) on all but \(o(L^{-2})\) crossing probability.

Consequently the crossing probability differs by \(o(L^{-2})\) from the sum of \(\pi_p\pi_q\) over unordered distinct pairs in the large band with \(u_p+u_q>1\). In that sum, pairs with one jump in \((\epsilon,\eta]\) contribute \(O_\theta(\eta/L^2+L^{-3}\lambda)\) for each fixed \(0<\eta<1/3\): the other jump ranges over an interval in \([1/3,1]\) of length \(u_p\), and \(\sum_{u_p\le\eta}\pi_p u_p\ll_\theta\eta/L\). On the remaining compact square the two empirical prime measures converge to their continuous product; the line \(u+v=1\) has zero limiting measure and the diagonal of equal prime indices is negligible since \(\sum_{p>x}\pi_p^2=O_\theta(1/x)\). Sending \(\eta\) to zero gives the constant
\[
 \frac{\theta^2}{2}\int_0^1\int_{1-u}^1\frac{dv\,du}{uv}
 =\frac{\theta^2}{2}\int_0^1\frac{-\log(1-u)}u\,du
 =\frac{\theta^2}{2}\zeta(2).
\]
Inserting bounded continuous pair tests in the same argument proves the conditional law. No step involves the competing Euler prefixes, so the expansion does not exclude a finite positive slope in Erdős #50.
