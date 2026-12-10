# The first non-Haar cubic chart has a Gumbel scale

2026-12-10. An explicit simultaneous-prime law after [the mixed-power phase theorem](mixed_power_fourier_clocks_and_dyadic_square_exception_20261210.md). This is about Haar output, which is stronger than local surjectivity.

Let the \(n\) coefficients of a diagonal cubic be independent Haar elements of \(\widehat{\mathbf Z}\). Call the eligible prime set \(\mathcal P=\{3\}\cup\{p:p\equiv2\bmod3\}\), including 2. Split primes never give Haar, for any finite cubic sum. At every eligible prime, the output is Haar iff the coefficient valuations include each of \(0,1,2\). Write \(\mathcal E_n(y)\) for Haar output at all eligible primes \(p\le y\).

**Limit law.** Let \(y=y_n\to\infty\) and set \(z=n/y^2\). If
\[
 z=\log y-2\log\log y+s+o(1)
\]
for a fixed real \(s\), then
\[
 \Pr(\mathcal E_n(y))\longrightarrow \exp(-e^{-s}/4).
\]
In particular the first eligible non-Haar prime is asymptotic in probability to \(\sqrt{2n/\log n}\). The same limit holds for independent uniformly sampled coefficients in an integer box \([1,B]\) if \(n\prod_{p\le y,\ p\in\mathcal P}p^3=o(B)\).

**Proof.** The chance of no coefficient of valuation \(v\) at \(p\) is \((1-(1-1/p)p^{-v})^n\). Counts \(v=0,1\) fail with total probability \(o(1)\) over \(p\le y\), since the \(v=1\) chance is at most \(e^{-n/(2y)}\) and the other even smaller. For valuation 2, primes \(p\le y/2\) contribute at most \(y e^{-2z}=o(1)\). Uniformly on \(y/2<p\le y\), the exact failure probability is \((1+o(1))e^{-n/p^2}\), since \(n/p^3=O(z/y)=o(1)\). By the fixed progression prime number theorem (also the fixed-modulus consequence of [Bombieri's mean value theorem](https://doi.org/10.1112/S0025579300005313)) and partial summation,
\[
 \sum_{\substack{y/2<p\le y\\p\equiv2\bmod3}}e^{-n/p^2}
 \sim\frac12\int_{y/2}^y\frac{e^{-n/v^2}}{\log v}\,dv
 \sim \frac{y e^{-z}}{4 z\log y}
 \longrightarrow e^{-s}/4 .
\]
For the first equivalence the progression error \(O(y/(\log y)^A)\) is multiplied by at most a constant times \(e^{-z}\), using the variation of the weight. The second follows by \(v=y(1-u/z)\), using the bound \(e^{-z/(1-u/z)^2}\le e^{-z-2u}\) on that interval. The maximum single-prime defect tends to zero and different primes are independent, so taking logs of the product gives the asserted Poisson zero-count. The first-prime asymptotic follows by monotonicity and taking fixed \(s\) arbitrarily far in either direction. For integer boxes the event depends only on residues mod \(\prod p^3\); total variation from the profinite joint experiment is at most \(n\prod p^3/B\).

## Deterministic height budget for forcing the same charts

For a finite \(S\subset\mathcal P\) and \(n\ge3\), put \(W=\sum_{p\in S}\log p\). Let \(B_{\min}\) be the smallest coefficient bound allowing Haar at every \(p\in S\). Then
\[
 \frac{3W}{n}\le \log B_{\min}
 \le \frac{3W}{n}+2\max_{p\in S}\log p .
\]
The lower bound sums mandatory valuation 1 and valuation 2 across the coefficients. To attain the upper bound, treat the primes one at a time and assign exponent 2 to the currently smallest log-loaded coefficient and exponent 1 to the second smallest; the remaining \(n-2\) coefficients get exponent zero at that prime. For every old pair in load order, the added weights are in opposite order, so the new absolute gap is bounded by the larger of the old gap and \(2\log p\). The final load range is therefore at most \(2\max\log p\), and the mean is \(3W/n\). For fixed \(n\) and primes through \(y\) the optimal log height is \(3y/(2n)+o(y)\). Thus an adaptive exact construction pays a prime-product height budget, while unstructured random coefficients fail at the first missing valuation-two slot.
