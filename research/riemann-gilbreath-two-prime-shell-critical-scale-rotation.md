# Critical two-prime shell widths are governed by three gaps, not Poisson

The [shrinking-shell estimate](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) gives uniform counts at some widths shrinking with log height. For **two named primes**, there is an exact arithmetic criterion for extending uniform relative counts to the entire regime wider than the mean spacing. It is bounded partial quotients of the logarithmic rotation. At the mean spacing itself the shell emptiness law has an explicit finite formula and cannot have the Poisson empty-window curve.

Fix a sign and mask, so the additive log height is c+i a+j b with i,j≥1, a=log p, b=log q and c fixed. Write alpha=a/b, irrational by unique factorization. A logarithmic upper endpoint T tests (T−ell,T], with 0<ell<b. Its expected main scale is ell T/(ab).

## Exact arithmetic dichotomy for wider-than-spacing windows

Consider the claim that the count is asymptotic to ell T/(ab) for **every sequence** T→infinity and shrinking ell with ell T→infinity. This claim holds if and only if alpha has bounded continued-fraction partial quotients. This does **not** decide which alternative holds for any particular ratio of logarithms.

For fixed T, all but O_(a,b)(1) of the eligible rows i form a full consecutive rotation block of N=T/a+O_(a,b,c)(1) points tested against a circular interval of length delta=ell/b. The O(1) error comes from the first available j=1 near the upper edge. If alpha has bounded partial quotients, use a continued-fraction decomposition of the block. A length-q_j convergent block has discrepancy O(1) in any circular interval, by comparison with the rational grid. For q_j≥1/delta, there are O(log(2+N delta)) usable convergent scales, each with bounded multiplicity. The remaining unprocessed block has length O(1/delta): the largest omitted denominator is comparable to 1/delta because partial quotients are bounded. By bad approximability any two points in that short block are separated by at least a constant times delta, so the interval contains O(1) of them. It also has expected count O(1). Therefore the full absolute count error is O_alpha(log(2+N delta)), uniform in the tested phase, and the relative error tends to zero whenever N delta→infinity.

Conversely, choose consecutive denominators Q,Q' with Q'/Q→infinity, and put N=floor(sqrt(Q Q')). All N rotation points lie within N/(Q Q')=o(1/Q) of the Q-point rational grid. At normalized interval width delta=1/(4Q), the fraction of circular upper endpoints yielding a hit is at most Q(delta+2N/(Q Q'))=1/4+o(1). Choose the log center near aN and vary it over one b-period; the bounded number of possible boundary rows costs only O(delta) additional hit probability. Thus there are actual empty log shells of these widths even though N delta→infinity. This proves the converse and quantifies the hole caused by a large continued-fraction digit.

## Empty-window law at the mean-spacing scale

Vary the upper endpoint uniformly over one b-period above a reference T_0. Use a common rotation block of N=T_0/a+O(1) rows and its circular gaps g_1,...,g_N (their sum is one). At width ell=b s/N, for any fixed s≥0 the exact common-block void probability is
```
V_N(s) = (1/N) sum_i (N g_i−s)_+.
```
Within each circular gap only upper endpoints at least delta beyond the preceding point give an empty window; that gap contributes exactly (g_i−delta)_+. The O(1) rows that change availability over the chosen b-period alter the probability by O_(a,b)(s/N), because each adds a possible hit on an interval of that length. This couples the rotation formula to the shell itself, not only to a rotation surrogate.

By [Slater's three-gap theorem](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/gaps-and-steps-for-the-sequence-n-mod-1/D03A3F36A89E9E89D3F168CF855A0F73), V_N is piecewise linear with at most three breakpoints. In particular no subsequence can have the unit-rate Poisson void curve exp(−s) on all s≥0. To see this even if some scaled gap lengths diverge, pass to a further subsequence on which the three breakpoints converge in [0,infinity]. On any open subinterval avoiding the finite limit breakpoints, each V_N is eventually affine. A pointwise limit there must be affine, whereas the exponential is strictly convex.

This separates the mesoscopic count and the microscopic address law. The exact material here is the named two-prime rotation, not a point-process law for actual prime gaps or a bound on the leading Gilbreath wall.
