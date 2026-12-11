# Joint Dickman extremes at nearby shifts, without full-period intervals

December 11, 2026. This extends [Kaczynski's fractional-cover extreme](slack_seminar_joint_shifted_smooth_tail_fractional_cover_20261211.md) in two ways. The lower bound works on **every** sufficiently long interval, not just a full period of the prime pools. And for distinct shifts at polynomial separation, the fractional saving from sharing disappears even if those shifts vary with the parameters.

Let \(L\to\infty\), \(y=K^{1/L}\), \(H\ge K\), and \(\log K\ge C L(\log L)^2\), with sufficiently large fixed \(C\). Fix \(m\), positive thresholds \(\theta_i\), and \(\Theta=\sum_i\theta_i<1\). Write \(E\) for the event \(S_y(n+h_i)>K^{\theta_i}\) at every mark on an arbitrary interval of \(H\) consecutive integers, counting an equality \(n=-h_i\) as exceptional for that mark.

**Nearby-shift theorem.** For any fixed \(A>0\), uniformly over pairwise distinct integers \(h_i\) with \(|h_i-h_j|\le K^A\), one has
\[
 \log\Pr(E)=-\Theta L(\log L+\log\log L)+O_{m,\theta,A}(L).
\]
In particular bounded physical distances cannot realize the all-mark extreme saving of a programmed prime-overlap chart in this parameter regime, though at a different range of \(y\) nearby shifts can realize the fixed-scale Dickman marginal trades.

## Upper bound: price shared primes sparsely rather than forbidding them

Take \(\eta=1/\log L\), and split at \(z=\max(2,y^{1/L},(\log K)^4)\). Remove inputs whose \(z\)-smooth part exceeds \(K^\eta\) at any mark, using [Shannon's shifted bound](shannon_erdos25_coherent_squarefree_tier_tail_20261211.md) at \(K'=K^{2\eta}\). Its relative exponent is \(\log z/(2\eta\log K)\ll1/(CL)\) in the given regime (up to the smaller \(O(\log L/L^2)\) term). The power error is also negligible on the target exponential scale by increasing \(C\). If \(z\) is bounded, a single high prime power gives a direct power error. The at most \(m\) zero inputs may be discarded separately.

As in the one-mark argument, choose at each remaining mark a divisor \(d_i\) with all primes above \(z\) and
\(K^{\theta_i-\eta}<d_i\le K^{\theta_i-\eta+1/L}\).
Let \(D=\operatorname{lcm}_i d_i\). Its size is at most \(K^{\Theta+O_m(1/L)}\), and for each \(D\) at most \(m^{\omega(D)}\) residue classes need be counted: at each prime choose a mark attaining its maximal exponent in \(D\). Thus the summed progression errors are a fixed negative power of \(K\).

Call a prime shared if it divides any nonzero difference \(h_i-h_j\); there are \(O_{m,A}(\log K)\) such primes. Write \(b_p=m\) on shared primes and \(b_p=1\) otherwise. On an actual hit, a nonshared prime occurs in at most one \(d_i\), so
\[
 K^{\Theta-m\eta}<\prod_i d_i\le\prod_{p\mid D}p^{b_p v_p(D)}.
\]
Use this inequality in the reciprocal sum, giving upper bound
\[
 K^{-t(\Theta-m\eta)}
 \prod_{z<p\le y}\left(1+\frac{m p^{-1+b_p t}}{1-p^{-1+b_p t}}\right),
 \qquad t=\frac{\log L+\log\log L}{\log y}.
\]
The log contribution of nonshared primes is \(O_m(L)\) by [the sharp second-log Euler estimate](slack_seminar_erdos25_shifted_dickman_second_log_20261211.md). For large \(L\), \(mt\le1/2\), and the extra log contribution from shared primes above \(z\) is at most \(O_{m,A}((\log K)z^{-1/2})=O(1)\). This gives the claimed upper exponent. The point is that a prime can be shared without being frequent enough to affect an extreme.

## Lower bound: one extra hit corrects the CRT overcount

The following argument also proves a more general statement. Suppose disjoint prime pools are available in \((y^{1-1/\log L},y]\), one for each block \(C\) of a fixed fractional cover \(\lambda_C\ge0\) of the thresholds, with \(\sum_C\lambda_C=\zeta<1\). Each pool has reciprocal mass \(\asymp1/\log L\), and its selected block agrees mod every prime of that pool. At each such prime designate the residue that hits that block. Let \(N_C(n)\) count those successful primes in its pool and
\[
 r_C=\left\lfloor\frac{\lambda_C L}{1-1/\log L}\right\rfloor+1
\]
for the positive weights. Then \(N_C=r_C\) for all used blocks implies the desired extreme.

Here is an interval lower bound for those exact hit counts. Set \(B(n)=\prod_C\binom{N_C(n)}{r_C}\). Pointwise their exact-count indicator dominates
\[
 B(n)-\sum_C(r_C+1)\binom{N_C(n)}{r_C+1}\prod_{C'\ne C}\binom{N_{C'}(n)}{r_{C'}}.
\]
When all \(N_C\ge r_C\), the right side is \(B(n)(1-\sum_C(N_C-r_C))\); when some count is below the threshold it is zero or nonpositive. Thus a single extra-hit correction suffices, without testing the entire primorial.

Expand each term into chosen prime subsets. The primes are distinct and pools are disjoint. Each tuple specifies one CRT class, and all involved moduli are at most
\(y^{1+\sum_Cr_C}\le K^{\zeta+O(1/\log L)}\).
For a given term each modulus identifies its tuple uniquely. Thus the aggregated progression errors, including the coefficients \(r_C+1\), are a fixed negative power of \(K\). If \(e_r(C)\) is the \(r\)-th elementary symmetric sum of reciprocals in the pool, the main term of \(B\) is \(M_*=\prod_C e_{r_C}(C)\). The ratio of a correction to this main term is at most the reciprocal mass of its pool, because \((r+1)e_{r+1}\le e_r\sum_p1/p\). So the exact-count probability is at least \(M_*(1-O(1/\log L))\), minus the negligible progression error. Ordered distinct prime selection, followed by Stirling, gives
\[
 \log M_*=-\zeta L(\log L+\log\log L)+O(L)
\]
as a lower bound. The mass per prime is negligible compared with the pool mass even after \(O(L)\) exclusions. All these estimates are uniform over the interval location and the actual consistent residues.

For the nearby-shift theorem, allocate disjoint comparable reciprocal-mass pools to the individual marks in the same thin top band; the prime reciprocal estimate gives the pools, and a designated mark can always be hit. The cover uses the singleton target weights and \(\zeta=\Theta\). It does not hurt if an unintended mark also hits one of these primes. This furnishes the matching lower bound for every allowed interval. For programmed charts with genuinely shared pools, the same proof transfers the fractional-cover lower bound from full periods to length \(K\) without changing the second logarithm.
