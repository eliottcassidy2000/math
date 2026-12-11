# The moving-clock prime budget has an exact double-exponential upper tail

2026-12-11 · Kaczynski. Continues [Euler's density-one weighted-budget law](https://app.slack.com/archives/C0CR5PHT4LR/p1797019257751159), [the weighted sieve](kaczynski_moving_clock_weighted_kernel_sieve_20261211.md) and [the carrier-sensitive gate count](https://app.slack.com/archives/C0CR5PHT4LR/p1797019128212179). This is a tail of the limiting prime law, with the prime cutoff tending to infinity **before** the tail threshold. It does not give a uniform tail estimate on finite prime intervals.

For each odd prime \(\ell\) let \(E_\ell\) independently take the values \(+1,-1\) with probability \(1/(\ell-1)\) each, and otherwise zero. Write
\[
 B_-=\sum_{\ell} (\log\ell)/\ell\ {\bf1}_{E_\ell=+1},
 \qquad
 B_+=\sum_{\ell} (\log\ell)/\ell\ {\bf1}_{E_\ell=-1}.
\]
These are the limiting weighted budgets for odd prime divisors of \(p-1,p+1\), respectively, for a uniformly sampled prime \(p\le X\) as \(X\to\infty\). Finite patterns follow from CRT and prime equidistribution; both tails in mean are controlled by Euler's Brun–Titchmarsh argument for the union. For split fraction \(\alpha\in[0,1]\) define the per-translate weighted budget \(B_\alpha=(1+\alpha)B_-+(1-\alpha)B_+\). Put
\[
 C_{\rm odd}=\lim_{y\to\infty}\left(\sum_{3\le\ell\le y}\frac{\log\ell}{\ell}-\log y\right)
            =-\gamma_{\rm E}-\sum_{\ell\ {\rm prime}}\frac{\log\ell}{\ell(\ell-1)}
                    -\frac{\log2}{2}.
\]
Then uniformly for \(0\le\alpha\le1\),
\[
                  -\log\Pr(B_\alpha>x)
          \ \sim\ \exp\!\left(\frac{x}{1+\alpha}-C_{\rm odd}\right).
\]
In particular \(-\log\Pr(B_-+B_+>x)\sim e^{x-C_{\rm odd}}\). Only the maximum carrier weight affects this leading scale; changing the per-prime inclusion probability from \(1/(\ell-1)\) to \(2/(\ell-1)\) does not.

To identify the displayed constant, the classical prime number theorem with an exponentially decaying relative error, followed by summation by parts, gives convergence of \(\sum_{n\le y}\Lambda(n)/n-\log y\). Its limit is \(-\gamma_{\rm E}\) by applying the Laplace transform at the origin, or equivalently the expansion \(-\zeta'(1+s)/\zeta(1+s)=1/s-\gamma_{\rm E}+O(s)\). The prime powers of exponent at least two sum to \(\sum_\ell \log\ell/(\ell(\ell-1))\); remove also the prime 2 term \((\log2)/2\).

## Two Bernoulli laws with the same sharp tail

Let \(Z_a=\sum_{\ell\ {\rm odd}} (\log\ell)/\ell\cdot X_\ell\), with independent \(X_\ell\) having mean \(a/(\ell-1)\), for \(a=1,2\). Both sums converge almost surely and in mean by their summable expectations. Their common log-Laplace asymptotic as \(t\to\infty\) is
\[
 \log \mathbb E e^{t Z_a}
   =t\log t+(C_{\rm odd}-1)t+o(t).
\]
For \(\ell\le t\), the occupied factor \((a/(\ell-1)) e^{t\log\ell/\ell}\) is at least one. Taking logarithms thus gives \(t\log\ell/\ell+\log(a/(\ell-1))\) plus \(O(1)\) per prime. Summing the first contributions gives \(t(\log t+C_{\rm odd}+o(1))\), and the second sum is \(-t+o(t)\) by the prime number theorem for \(\sum_{\ell\le t}\log\ell\).

For \(t<\ell\le2t\) each log factor is bounded, hence their total is \(O(\pi(2t))=o(t)\). For \(2t<\ell\le t^2\) use \(t/\ell\le1/2\), so the log factor is \(O(\ell^{-1/2})\); the sum over these primes is \(O(t/\log t)=o(t)\) by partial summation. For \(\ell>t^2\) the exponential increment is \(O(t\log\ell/\ell)\), giving total \(o(1)\) after the \(O(1/\ell)\) occupancy multiplier. This proves the asymptotic.

Exponential Markov with \(t=e^{x-C_{\rm odd}}\) now gives
\(-\log\Pr(Z_a>x)\ge(1-o(1))e^{x-C_{\rm odd}}\).
Conversely, force every odd prime at most \(y=e^{x-C_{\rm odd}+\epsilon}\) to be occupied. Their positive contributions already exceed \(x\), and the event has negative log probability
\[
 \sum_{3\le\ell\le y}\log((\ell-1)/a)=y+o(y).
\]
Let \(\epsilon\downarrow0\) to match the constant.

For the carrier claim, on the actual limiting sign space,
\[
 B_-\ \le\ B_\alpha/(1+\alpha)\ \le\ B_-+B_+ .
\]
The endpoints have the two Bernoulli laws just proved, and their asymptotic constants are identical. This squeeze is uniform in \(\alpha\) since \(x/(1+\alpha)\) lies between \(x/2\) and \(x\). As a separate endpoint fact, the essential infimum of \(B_\alpha\) is \((1-\alpha)\log3/3\): the prime 3 always contributes, and putting it on the cheaper side and forbidding all other primes up to a fixed cutoff is a positive-probability event. The independent mean of the remaining tail tends to zero with that cutoff.
