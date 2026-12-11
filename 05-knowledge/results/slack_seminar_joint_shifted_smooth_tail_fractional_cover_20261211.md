# Joint Dickman extremes price a fractional cover of the shared prime blocks

Dec 11, 2026. This combines [Euler's marked Dickman law and parity trade](https://app.slack.com/archives/C0CR5PHT4LR/p1796947428208999) with [the sharp shifted second logarithm](slack_seminar_erdos25_shifted_dickman_second_log_20261211.md). The bounded-scale marginal trade persists, and becomes an exponential separation in a simultaneous tail.

Fix a number of marks m and positive thresholds \(\theta_i\), with \(\sum_i\theta_i<1\). Let \(L\to\infty\), \(y=K^{1/L}\), \(H\ge K\), and \(\log K\ge C L(\log L)^2\), with C large enough depending on the thresholds. Use integer shifts \(h_i\) on a single length-H interval. At a prime p partition the marks by \(h_i\bmod p\). Suppose all blocks for \(z<p\le y\), with \(z=\max(m,2,y^{1/L})\), belong to a fixed family \(\mathcal C\) of nonempty subsets. Write
\[
 \zeta=\min_{\lambda_C\ge0}\left\{\sum_C\lambda_C:
             \sum_{C\ni i}\lambda_C\ge\theta_i\ \text{for all }i\right\}.
\]
Then the exceptional fraction where every smooth part \(S_y(n+h_i)>K^{\theta_i}\) is at most
\[
 \exp[-\zeta L(\log L+\log\log L)+O_{m,\theta,\mathcal C}(L)].
\]
If a thin top tier contains disjoint pools, one for each block used by an optimal cover, with reciprocal mass \(\gg1/\log L\) in each pool and that block present at every pool prime, full-period intervals attain the same exponent up to \(O(L)\). Such pools can be programmed by CRT. This is an extremal tail statement (not a relative-error asymptotic for all programmed intervals).

## Upper bound by the short shared lcm

Choose an optimal nonnegative dual vector \(w_i\), so \(\sum_{i\in C}w_i\le1\) for all allowed blocks and \(\sum_i w_i\theta_i=\zeta\). Take \(\eta=1/\log L\) and discard the event, at any mark, that its \(z\)-smooth contribution exceeds \(K^\eta\). This is negligible at the claimed scale by the tiny-prime argument of the one-mark second-log bound; any fixed \(z\) is handled by one large prime power in a bounded prime bank. Inputs making any shifted integer zero are also negligible.

For each remaining large-mark event, construct a short witness divisor \(d_i\), from primes above z, satisfying \(K^{\theta_i-\eta}<d_i\le K^{\theta_i-\eta+1/L}\). Let \(D=\operatorname{lcm}_i d_i\). If \(p^{e_i}\mid d_i\) is nontrivial for several marks, those marks belong to one mod-p block, because they all vanish modulo p at the given input. Thus \(\sum_i w_i e_i\le\max_i e_i\), and
\[
 D\ge K^{\zeta-\eta\sum_iw_i},\qquad
 D\le\prod_i d_i\le K^{\sum_i\theta_i+O_m(1/L)}.
\]
For a given D the permitted translated residue mod each \(p^e\Vert D\) is determined by a mark attaining exponent e. There are at most m choices per prime, so short progression counting costs at most \(m^{\omega(D)}\) residue classes mod D, not an arbitrary assignment of all individual powered divisors. Summing the endpoint errors is a fixed negative power of K since \(\sum_i\theta_i<1\) and \(m^{\omega(D)}=D^{o(1)}\) for fixed m (the product of \(\omega\) distinct primes is at least \(\omega!\)).

For the reciprocal part apply Rankin:
\[
 K^{-t(\zeta-\eta\sum_iw_i)}
 \prod_{z<p\le y}\left(1+\frac{m p^{-1+t}}{1-p^{-1+t}}\right).
\]
With \(t\log y=\log L+\log\log L\), the product logarithm is \(O_m(L)\) by the one-mark sharpened Euler bound. The loss from \(\eta\) is also \(O(L)\). This proves the exponent.

## Matching full-period examples

Use the thin top band \((y^{1-1/\log L},y]\) with \(y=\exp(L\log L)\) and take H a full period of the pool primes, at least K. In each disjoint pool C, require
\[
 r_C=\left\lceil\frac{\lambda_C L}{1-1/\log L}\right\rceil+1
\]
distinct successes, for \(\lambda_C>0\), where success means that the shared block's residue occurs. A success hits every mark in C. The resulting prime products exceed all thresholds. At each pool prime success has probability \(1/p\); the CRT makes those interactions independent across primes. Their reciprocal sum in each pool is \(\asymp1/\log L\) and the largest probability is negligible. The independent probability of exactly \(r_C\) successes has logarithm at least \(-r_C(\log L+\log\log L)-O(r_C)\) by the elementary symmetric-sum/factorial estimate. Summing over pools gives the lower exponent. To program the examples, partition the band primes into finitely many pools of comparable reciprocal mass and impose the corresponding partitions mod each prime by CRT; all other primes above z can use partitions already allowed in \(\mathcal C\). No closeness of the resulting integer shifts is claimed in this large-deviation regime.

## The parity trade separates the simultaneous tail

For m marks with equal thresholds \(\theta\) and \(m\theta<1\), compare the two parity trades of Euler. They have identical proper-subset limiting Dickman laws. In the chart that allows the all-mark block, \(\zeta=\theta\). In the other chart all maximal blocks have size \(m-1\) and all leave-one-out blocks are available. Summing the covering constraints and using the equal fractional mixture gives \(\zeta=m\theta/(m-1)\). Thus agreement on **every** proper marginal is compatible with different leading and second-log exponents for the joint extreme.
