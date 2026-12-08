# Erdős #50: a rational slope must already recruit an atypical small-prime prefix

This is a pointwise reduction for [the pinned Erdős #50 problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean), not a solution. The [old Farey budget](erdos50_farey_prime_budget_20261207/FAREY-BUDGET.md) forces excess selected-prime counts in a prime head retaining characteristic scale \(h^{-\alpha}\). Here the same rare sector is forced in *each much smaller prefix*, even a polylogarithmic prefix. This complements the [marked large-prime band](pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md), where a hypothetical slope does not bias the large-prime count.

Let \(Y=\sum_p a_pB_p\), where \(a_p=-\log(1-1/p)\), and the independent Bernoulli odds are \(\mathbb P(B_p=1)=1/p\). Let \(Y_y=\sum_{p\le y}a_pB_p\), \(T_y=Y-Y_y\), \(K_y=\sum_{p\le y}B_p\), \(L=\log(1/h)\), and \(t=-\log x\) for a fixed rational \(x\in(0,1)\) that is not a finite Euler product. Suppose \(Y\) has positive finite derivative \(\lambda\) at \(t\). Write \(\mathcal A_h=\{Y\in t+hI\}\), for any fixed bounded interval I of positive length; its probability is \((\lambda|I|+o(1))h\). In particular \(x=3/4\) is eligible: if a finite prime product uses any odd prime, the largest selected prime survives in its reduced denominator; using just the prime 2 gives only 1/2.

## 1. Sharp tail trimming at the scale of the landing event

Set \(a_y=-\log(1-1/y)\) for real \(y>1\). For every fixed \(c>0\) and \(A>1\), at \(y=L^A\) one has
\[
 \Pr\!\left(T_y\ge \frac{cL}{\log L}a_y\right)
 =\exp(-(c+o(1))L).
\]
The upper bound with exponent \(-c+o(1)\) in units of L holds for **any** \(y=y(h)\to\infty\). To prove it, put \(s=(\log L)/a_y\). Since \(0\le a_p\le a_y\) for \(p>y\), convexity gives
\[
 \log\mathbb E e^{sT_y}
 \le \sum_{p>y}\frac{e^{sa_p}-1}{p}
 \le \frac{L-1}{a_y}\sum_{p>y}\frac{a_p}{p}
 \ll \frac{L}{\log y}=o(L).
\]
The final estimate uses the PNT by partial summation. Apply Markov with the displayed threshold. In particular \(c>1\) makes the discarded mass \(o(h)\), even without a pointwise derivative assumption. This is an absolute bound at scale h, not merely a high-probability bound.

For the lower bound at \(y=L^A\), fix \(\epsilon>0\) and use only primes \(p\in(y,(1+\epsilon)y]\). There are \(N\asymp_\epsilon y/\log y\) available. Each selected prime contributes at least \((1+o(1))a_y/(1+\epsilon)\). Choose \(k=\lceil(1+2\epsilon)c L/\log L\rceil\); \(k=o(N)\). The probability of exactly k selections in this block is at least
\[
 \binom Nk[(1+\epsilon)y]^{-k}\prod_{y<p\le(1+\epsilon)y}(1-1/p).
\]
The product tends to 1 and \(\binom Nk\ge(N/k)^k\). Taking logs gives at least \(-(1+2\epsilon)cL+o(L)\). Let \(\epsilon\downarrow0\). Thus trimming more aggressively than the indicated threshold cannot give an \(o(h)\) conclusion merely by bounding the **unconditional** tail.

As a consequence, the entire local mass up to \(o(h)\) comes from prefixes through \(y=L^A\) already landing within \(O(L^{1-A}/\log L)\) of t. There is a subpolynomial cutoff in address height as well: take \(y=(L/\log L)b(L)\), with \(b(L)\to\infty\) and \(b(L)=o(\log L)\). Then \(T_y=O(1/b(L))\) off an \(o(h)\) event, while **every** prefix up to y has radical at most \(\exp((1+o(1))y)=h^{-o(1)}\). This is compatible with the old superpolynomial full-height obstruction: the latter concerns the full marked landing, not its short initial part.

## 2. The count obstruction holds throughout the logarithmic hierarchy

A prefix with \(Y_y\) close to t has \(\prod_{p\le y:B_p=1}(1-1/p)\) comparably close to x. The old [integer determinant budget](erdos50_farey_prime_budget_20261207/FAREY-BUDGET.md) therefore gives, with conditional probability \(1-o(1)\) on \(\mathcal A_h\),
\[
 \begin{split}
 y=L^A,\ A>1:&\qquad K_y\ge \frac{\log\log L}{\log 2}-O_{A,x,I}(1),\\
 y=\exp(L^\theta),\ 0<\theta\le1:&\qquad K_y\ge
 \frac{\theta\log L}{\log 2}-O_{x,I,\theta}(1).
 \end{split}
\]
In the second case, \(\log(1/(h+L a_y/\log L))=L^\theta-O(\log L)\); in the first it is \((A-1)\log L+O(\log\log L)\). Using the determinant budget with these effective errors proves the inequalities. The second estimate holds simultaneously on any fixed compact \(\theta\)-interval in \((0,1]\), with a uniform bounded additive error: check a grid of mesh \(1/\log L\), apply the uniform tail estimate and union bound (only \(O(\log L)\) tests), then use monotonicity of \(K_y\) between grid sites.

Thus the conditional prefix-count profile must dominate the line of slope \(1/\log2=1.44269\ldots\), whereas the ordinary profile is asymptotically the line of slope 1. At any fixed mesoscopic \(\theta\) the forcing event has ordinary probability at most
\[
 L^{-\theta I(1/\log2)+o(1)},\qquad I(v)=v\log v-v+1,
\]
but accounts for **all but \(o(h)\)** of the local landing probability. This follows by the usual exponential moment of a Bernoulli count, with mean \(\log\log y+O(1)\). At \(3/4\), the marked large-prime window can still carry its previously proved ordinary Poisson law under the slope hypothesis; the anomalous count is already required far earlier in the prime tape. Replacing the entire landing-conditioned tape by an ordinary Poisson prefix is therefore invalid, even if the high-prime part of that approximation is exact.

## 3. A localized tilt that exposes the same missing mass

Change only the odds for primes up to \(y=\exp(L^\theta)\) by a factor z>1, leaving the tail unchanged. Its likelihood ratio is exactly
\[
 z^{K_y}\Big/\prod_{p\le y}\left(1+(z-1)/p\right).
\]
This is a changing probability law used as a probe; it is not Erdos's distribution with a different normalization. Mertens' estimate gives denominator \(\asymp_z(\log y)^{z-1}\). Restricted to the forced prefix sector, the tilted landing mass is at least a constant times
\[
 h\,L^{\theta[(1/\log2)\log z-(z-1)]}.
\]
The exponent is maximized at \(z=1/\log2\), where it is \(\theta I(1/\log2)>0\). The rare part can thus be amplified using **only the small-prime** weights, without changing any of the pivot primes at power-height \(h^{-\alpha}\).

## Remaining step

The determinant cost, the sharp discarded-tail bound, and the tilt do not bound the original weighted mass *inside* the forced prefix sector. That is now a more localized target: prove an untilted cluster bound \(o(h)\), or find a persistent discrepancy between adjacent microscopic intervals, **after** the small-prime profile is forced. Bounding its probability without the landing constraint gives a negative power of \(\log(1/h)\), not a negative power of \(1/h\), and does not suffice. No submission was made.
