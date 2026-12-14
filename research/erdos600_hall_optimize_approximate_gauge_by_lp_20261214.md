# Optimize the approximate Hall gauge, not only the row split

In the [sparse Hall perturbation scheme](https://github.com/eliottcassidy2000/math/blob/01cd5fde0bc5a693aa05f073b96fe7bc8e46bb8c/research/erdos600_hall_approximate_gain_defects_certified_decoder_20261214.md), fix which \(k\) two-parent rows stay exact, but **do not fix a gauge**. The smallest physical induced \(\ell^1\) error over all consistent replacements of the other rows is attained, and a proxy with a certificate within any given rational tolerance \(\eta>0\) of that minimum is computable in polynomial time in the input bits and \(\log(1+1/\eta)\). No enumeration of candidate gauges is needed. Unary rows are left exact.

## Rational threshold test

For a trial rational error \(\epsilon\ge0\), use LP variables \(\mu_v\ge1\), \(s_e\ge0\), \(d_{ev}\ge0\). Only unmarked two-parent rows appear:
\[
 -d_{ev}\le c_{ev}\mu_v-s_e\le d_{ev},\qquad
 \sum_{e\ni v}d_{ev}\le\epsilon\mu_v.
\]
All constraints are linear at fixed \(\epsilon\). The proxy is \(c'_{ev}=s_e/\mu_v\). These inequalities are precisely the worst physical column bound after clearing each positive denominator. In the other direction any feasible positive gauge can be rescaled to \(\mu_v\ge1\), scaling every \(s_e\) and \(d_{ev}\) equally. Clamp each \(s_e\) to the interval between the two positive numbers \(c_{eu}\mu_u,c_{ev}\mu_v\); this makes every replacement coefficient strictly positive without increasing either endpoint's error. Hence the LP preserves the exact threshold, with the same support and the same parity-transversal guarantee.

An upper bound is \(U=\max_v\sum_{e\ni v}c_{ev}\) over unmarked two-parent rows: \(s_e=0\) gives that bound before clamping. Bisect the interval \([0,U]\), with an initial zero test, until a feasible rational upper endpoint is within \(\eta\) of the infimum. Rational LP supplies a proxy of polynomial bit length at that endpoint. The [joint gain-bank decoder](https://github.com/eliottcassidy2000/math/blob/354ce37f6cdf51c219dee0f1f3f674d10efc656e/research/erdos600_hall_contracted_active_tree_gain_banks_20261214.md) then optimizes the proxy; its optimizer on the original matrix is within \(2(\epsilon_*+\eta)\) of optimum. Reporting the actual worst proxy column can tighten the certificate further. This does not optimize which rows are marked.

## The infimum is not lost when gauges escape

For attainment, take proxies and gauges tending to the infimum \(\epsilon_*\). The proxy coefficients are bounded by the original coefficients plus the bounded trial errors. Pass to a subsequence where every coefficient converges and where each ratio \(\mu_u/\mu_v\) converges in \([0,\infty]\). Group vertices when this limiting ratio is finite and strictly positive. The classes have a strict total order by relative scale, and each class has compatible internal limiting gauges (divide by any chosen representative of that class).

On rows within a scale class, the limiting proxy already satisfies the gauge consistency equation. Keep it, clamping as above so that any zero coefficient is repaired without increasing column errors. On a row across classes, the endpoint \(f\) with faster growing gauge relative to the other endpoint \(s\) had limiting proxy coefficient zero, since
\(\mu_f c'_{ef}=\mu_s c'_{es}\) and \(c'_{es}\) stays bounded. The faster endpoint's limiting physical error is therefore \(c_{ef}\). Multiply internal gauges of the ordered classes by successively increasing powers of a sufficiently large finite real number. For a cross-class row, set the new coefficient at the slower endpoint exactly to \(c_{es}\); the faster endpoint must then take \(c_{es}\mu_s/\mu_f\). For a large enough finite scale ratio, this is positive and at most \(2c_{ef}\) on every cross-class row. Thus neither endpoint pays more than its limiting error. Finitely many rows allow one common scale choice. Every column meets \(\epsilon_*\), proving attainment over real gauges. The LP procedure needs only rational approximations and makes no claim that the minimizing threshold is rational.

This is a finite leakage certificate. It does not supply a graph construction attaining the pointwise Erdős #600 gap.
