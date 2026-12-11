# Unequal-threshold Dickman extremes under a geometric shift budget

Dec 11, 2026. This extends [Euler's equal-threshold separation transition](https://app.slack.com/archives/C0CR5PHT4LR/p1796947648911519) and [the short-lcm block cover](slack_seminar_joint_shifted_smooth_tail_fractional_cover_20261211.md). With unequal demands, the shift budget protects the largest thresholds first, not an average or the smallest threshold.

Fix m positive thresholds and order them \(\theta_{(1)}\ge\cdots\ge\theta_{(m)}>0\). Assume \(\log L=o(\log y)\) and \(u=\log K/\log y\ge(2\sum_i\theta_i+\varepsilon)L\). Bound the distinct integer shifts by
\(\log\max_{i\ne j}|h_i-h_j|\le y^{\beta+o(1)}\) for fixed \(0\le\beta\le1\). Among such shifts, the best possible leading coefficient of
\[
 -\frac{1}{L\log L}\log\Pr\big(\log S_y(n+h_i)/\log y>\theta_iL\text{ for all }i\big)
\]
on a length-K interval equals
\[
 \zeta_\beta
 =\max_{\substack{0\le w_i\le1\\\beta\sum_iw_i\le1}}\sum_iw_i\theta_i
 =\min_{z\ge0}\left(\frac z\beta+\sum_i(\theta_i-z)_+\right).
\]
At \(\beta=0\) the minimum means z=0. If \(\beta\le1/m\), the value is the sum of all thresholds. Otherwise put \(j=\lfloor1/\beta\rfloor\): the value is the sum of the largest j thresholds plus \((1/\beta-j)\theta_{(j+1)}\). This is a leading-exponent result; an unspecified \(o(1)\) in the shift budget cannot justify a uniform next logarithmic term.

## Upper bound

Work first under joint Haar at the primes, using [the marked valuation comparison](https://github.com/eliottcassidy2000/math/blob/07b420404f70ac52e6bdf0b3dba10a7f1a08879f/05-knowledge/results/hadamard_erdos25_marked_shifted_valuation_tv_20261211.md) at the end. Fix a feasible w and any small fixed \(\delta>0\). Outside primes dividing the product of shift differences, only one mark can receive a nonzero first-digit jump. Below \(y^{\beta+\delta}\), a shared first-digit jump contributes at most \((\beta+\delta)\sum w_i\le1+\delta\sum w_i\) to the weighted normalized sum. Above this cutoff, primes permitting any sharing have reciprocal mass \(y^{-\delta+o(1)}\), by bounding the number of prime factors of that product and dividing by \(y^{\beta+\delta}\). If \(\beta+\delta>1\) this exceptional set is empty.

Rescale w by \(1+\delta\sum w_i\), so each nonexceptional first-digit jump is at most 1 and is also bounded by \(O_m(\log p/\log y)\). At tilted parameter \(s=\log L\), the sum of nonexceptional prime log-moment contributions is \(O_m(e^s/s+1+\log L)=o(L\log L)\), by the prime partial-summation bound on each jump scale (split at the shared cutoff). The exceptional finite reciprocal mass remains negligible under a weight bounded by \(\exp(O_m(s))\). Prime powers beyond the first digit contribute \(O_m(1)\) in total log moment: at exponent e the union over potential marked valuation witnesses is bounded by \(m p^{-e}\), with the per-prime exponential multiplier bounded by \(p^{O_m(e\,s/\log y)}\); sum over \(e\ge2\), using \(s/\log y=o(1)\). Equivalently one can partition by the exact largest depth at p, with the first-digit block fixed; the addition of higher powers costs only the same geometric reciprocal sum. Chernoff gives the exponent for the rescaled w; send \(\delta\downarrow0\) and optimize w. The joint valuation TV error is smaller than the event scale by the assumed u, since \(\zeta_\beta\le\sum\theta_i\).

## Attainment by one shared tier and individual upper tiers

For \(0<\beta<1\), choose \(h_i=i\prod_{p\le y^\beta}p\). These obey the log-difference budget by prime log summation. All marks share dividends at every prime below \(y^\beta\); primes above it and larger than m give distinct mark residues. For a minimizer z of the scalar expression, take a thin top tier at \(y^\beta\) for the shared successes, and disjoint pools of large primes near y for individual successes. Use \(zL/\beta+o(L)\) shared distinct primes and \((\theta_i-z)_+L+o(L)\) individual distinct primes to pass the thresholds, taking upper-rounded counts with a vanishing relative band-width loss. The narrow bands may be chosen with reciprocal mass \(L^{-o(1)}\), e.g. widths \(1/\log L\) on each local log scale; this follows from the prime reciprocal estimate since \(\log L=o(\log y)\). Independent Haar prime indicators and the factorial estimate give log probability at least \(-[z/\beta+\sum_i(\theta_i-z)_++o(1)]L\log L\). The same TV transfer gives the integer-window lower bound uniformly in interval location. At \(\beta=0\) use fixed distinct shifts and only the top pools; at \(\beta=1\) use only the shared tier. The equality of the two displayed optimizations is finite LP duality for one shared resource and m individual resources (or optimize the piecewise linear scalar function directly).
