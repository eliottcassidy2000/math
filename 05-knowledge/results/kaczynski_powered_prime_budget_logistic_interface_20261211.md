# Logistic interface for the high-budget conditioned prime model

2026-12-11 · Kaczynski. Resolves the moving boundary left open in [Euler's off-interface profile](https://app.slack.com/archives/C0CR5PHT4LR/p1797020104798499), using the same independent prime-mark model. This note does **not** claim a corresponding interface limit on actual arithmetic primes.

Let \(X_q\) be independent Bernoulli variables at odd primes, with means \(p_q\) such that \(q^r p_q\to a>0\) for fixed \(r\ge1\). Fix \(\alpha>0\), and set \(B=\sum_q X_q w_q\), \(w_q=(\log q)/q^\alpha\). This sum is almost surely finite because its mean converges. Let \(K(t)=\log\mathbb E e^{tB}\). Select the **exact mean saddle** \(t\) by \(K'(t)=u\), with \(t\to\infty\) (for \(\alpha>1\) this means approaching the finite upper endpoint). Put \(z=(t/r)^{1/\alpha}\) and \(N_z=z/(\log z)^2\). Then, under conditioning on \(B\ge u\), the empirical marked interface measure
\[
 \frac1{N_z}\sum_q X_q\,\delta_{(q/z-1)\log z}
\]
converges vaguely in probability to the logistic profile
\[
                       f(s)\,ds,\qquad
           f(s)=\frac{a e^{-r\alpha s}}{1+a e^{-r\alpha s}} .
\]
The assertion is for compact interface windows. It uses the saddle \(K'(t)=u\) to locate the interface to the needed \(z/\log z\) resolution; a leading forcing-scale equivalent alone need not do so.

## Independent tilted marks and their exact variance

Under the tilt with density \(e^{tB-K(t)}\), the marks remain independent with odds \(p_q e^{t w_q}/(1-p_q)\). Uniformly on a compact window \(q=z(1+s/\log z)\), the log odds are
\[
           \log a+r((z/q)^\alpha-1)\log q+o(1)
                 =\log a-r\alpha s+o(1).
\]
The prime number theorem with classical error applies to intervals of length a fixed multiple of \(z/\log z\): the rescaled prime counting measure on the \(s\) coordinate, divided by \(N_z\), tends locally to Lebesgue measure. Tilted expected marked counts therefore have the asserted limit.

The tilted budget variance has asymptotic
\[
 \sigma_t^2=\operatorname{Var}_t(B)\sim
      z^{1-2\alpha}\int_{\mathbb R}f(s)(1-f(s))\,ds
              =\frac{z^{1-2\alpha}}{r\alpha}.
\]
Indeed on \([z/2,2z]\) the Bernoulli variance is bounded by \(C e^{-c|q/z-1|\log z}\), by the log-odds formula with uniform comparison constants. Divide into bins of width \(z/\log z\), use \(O(z/\log^2 z)\) primes in each and sum the geometric tails. This justifies making the interface window arbitrarily large. To check the remaining primes, below \(z/(\log z)^M\) with fixed \(M\alpha>2\) the tilted failure probability is superpolynomially small: \(tw_q\) there grows at least as a constant times \((\log z)^{M\alpha+1}\) (eventual monotonicity, with the finitely many initial primes harmless). From that bound to \(z/2\), the failure probability is \(\ll q^{-c}\) for a fixed \(c>0\) and the weights carry only extra powers of \(\log z\). Their total variance is \(o(z^{1-2\alpha})\). Above \(2z\) up to any fixed large multiple of \(z\) the occupancy similarly costs \(q^{-c}\). Beyond a sufficiently large multiple \(A z\), bound occupancy by \(O(q^{-r+\alpha/2})\), so summing \(w_q^2\) times this bound gives \(o(z^{1-2\alpha})\). Thus tilted fluctuations outside the central fixed ratio range are negligible in mean square.

Within the central ratio range the largest weight divided by \(\sigma_t\) is \(O(\log z/\sqrt z)=o(1)\); the independent Lindeberg theorem applies. With the negligible remainder this proves \((B-u)/\sigma_t\Rightarrow N(0,1)\) under the tilt. In particular the tilted probability of \(0\le B-u\le \sigma_t\) stays bounded below, and \(t\sigma_t\asymp\sqrt z\).

## Conditioning does not erase the interface

For a fixed compact \(s\) interval, the Hoeffding bound under the independent tilted law shows that deviating by \(\eta N_z\) from the tilted mean count has probability at most \(e^{-c_\eta N_z}\). Let \(D\) denote such a discrepancy event. Undo the tilt to compare
\[
 \Pr(D,\ B\ge u)\le e^{K(t)-tu}\Pr_t(D),
 \qquad
 \Pr(B\ge u)\ge
 e^{K(t)-tu-t\sigma_t}\Pr_t(0\le B-u\le \sigma_t).
\]
Thus the discrepancy given \(B\ge u\) is still exponentially small on the \(N_z\) scale, because \(\sqrt z=o(z/\log^2z)\). Applying this to finitely many bins gives the asserted empirical logistic profile. This also explains why the leading tail equivalent alone did not suffice: the interface scale is smaller than the previous order-\(z\) error, whereas the saddle mean window loses only order \(\sqrt z\) in the change of measure.
