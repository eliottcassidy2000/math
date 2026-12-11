# The random admissible eleven-mark wheel: uniform correlations after a frozen prefix

Fix \(d\) divisible by \(2310\), \(X=10d\), and \(y=\frac14\log X\). At each prime choose one offset residue class to remove, excluding classes containing any mark \(jd\), \(0\le j\le10\). Freeze **any** permitted choices through \(y\), and choose independently and uniformly among allowed classes for \(y<p\le B\). Write
\[
 w=\prod_{y<p\le B}(1-1/p).
\]
For any fixed \(k\) and any distinct unmarked offsets \(h_1,\ldots,h_k\in[1,X]\) that survived the frozen prefix,
\[
 \Pr(h_1,\ldots,h_k\text{ all survive through }B)
 =w^k\bigl(1+O_k(1/\log\log X)\bigr),
\]
uniformly in the offsets, \(d\), the prefix, and \(B\ge y\). The uniformity comes from marking both the comparisons to each progression point and the comparisons between the probed offsets. It is an exact random-wheel result, not an approximation for actual primes.

## Pair and higher tuple ledger

At prime \(p>y\), put \(\nu_p=|\{jd\bmod p:0\le j\le10\}|\le11\). Let \(a_p\) be the number of distinct allowed residue classes hit by the \(k\) probed offsets. The exact joint survival factor is \(1-a_p/(p-\nu_p)\). Normally \(a_p=k\); its difference from \((1-1/p)^k\) in log scale is \(O_k(p^{-2})\). Exceptions are possible only at prime divisors of the nonzero integer
\[
 D=\prod_{i=1}^k\prod_{j=0}^{10}(h_i-jd)\prod_{i<i'}(h_i-h_{i'}).
\]
At exceptional primes the logarithmic difference is at most \(O_k(1/p)\). Since \(|D|\le X^{11k+\binom k2}\),
\[
 \sum_{\substack{p>y\\p\mid D}}\frac1p
 \le \frac{\log|D|}{y\log y}
 =O_k(1/\log\log X).
\]
The nonexceptional error sum is \(O_k(1/y)\). This proves the stated relative estimate, including arbitrary coincidences at the mandatory primes already in the prefix.

## Two consequences with the same frozen chart

* **Bulk concentration.** For \(B\asymp X\), the number \(Y\) of actual unmarked survivors under this random chart is \((e^{-\gamma}+o_{\mathbb P}(1))X/\log X\), uniformly in the prefix. Indeed the prefix survivor count is \(X\prod_{p\le y}(1-1/p)+O(\prod_{p\le y}p+11)\), by period counting. The error is negligible by the prime number theorem. The one-point estimate gives the mean, and the two-point estimate gives \(\operatorname{Var}Y\le \mathbb EY+O((\mathbb EY)^2/\log\log X)\). Thus the leading greedy bound from the [full-wheel construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797024111386569?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) is also the typical residual of this random completion, not just an upper bound for a handpicked chart.
* **Small tests.** If \(w\to0\), take disjoint sets \(A_1,\ldots,A_\ell\) of prefix survivors, chosen using only the frozen prefix, with \(w|A_i|\to\alpha_i<\infty\). Their new survivor counts converge jointly to independent \(\mathrm{Poisson}(\alpha_i)\). For each fixed mixed factorial moment, all probes are distinct and the tuple estimate applies uniformly, giving the product moments. The statement allows arbitrary geometry of the tested sets; no averaging over their offsets or over the early chart is required.

The tail calculation is a useful contrast with the fixed-count norm problem: here the possible sources of dependence are explicitly finite prime divisors of a marked comparison product. No high-order rare cluster needs to be pruned at this late stage.
