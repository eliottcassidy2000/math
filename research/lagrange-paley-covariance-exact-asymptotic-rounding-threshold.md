# The exact asymptotic threshold for Paley covariance rounding

The [square-root budget](https://github.com/eliottcassidy2000/math/blob/0eb7b4c74d0c18df48b9cb77d0c4eaf8cb32b0a2/research/lagrange-paley-covariance-square-root-budget.md) leaves a gap between sufficient and necessary coefficients. It closes for the statistic actually used: twice the uncentered mean product of normalized traces at the first N odd degrees, rounded to the nearest of −1,0,1. Let N_min(q) be the smallest N that classifies every pair of ordinary elliptic curves over F_q with full rational two-torsion. Let x_* be the unique root in (33/16,21/10) of

    sinc(x) − sinc(5x) = 1/2,   sinc(x)=sin(x)/x.

Then along primes q≡3 mod 4,

    N_min(q)/√q → x_*/4 = 0.5192228104... .

The same sufficient upper coefficient applies uniformly through prime powers q≡3 mod 4. It applies to every sufficiently large N on that scale, not merely a selected N. At primes the governing hostile pair is **8 and 12**, not 4 and 8. This sharpens one pooled statistic only; one exact labeled trace is a different measurement.

## Reduction to fixed base traces

Work with positive trace magnitudes after absorbing signs. Same-field pairs are harmless throughout any window N/√q≥x_*/4+ε by the earlier finite bound. If t>u and t grows, the earlier estimate gives

    |C_N| ≤ (2√q/N) t/(t²−u²)
          ≤ (2√q/N) t/(8t−16),

since nonzero full-two-torsion traces are multiples of four. The limiting upper bound is 1/(4c)<1/2 whenever c=N/√q has limit above x_*/4. Thus in a putative sequence of bad pairs at the upper threshold, pass to a subsequence with fixed t=4m>u=4n>0. The earlier universal cutoff also lets us assume c≤2/3. With x=4c the limiting error is

    sinc((m−n)x) − sinc((m+n)x).

This follows by expanding arccos(2m/√q)=π/2−2m/√q+O(q^(−3/2)) at fixed m and applying the exact odd-degree geometric sum. We only need x∈[x_*,8/3].

- If m−n≥2, the absolute error is at most 3/(4x), since m+n≥4.
- If m−n=1 and m+n≥7, its absolute value is at most (sin x+1/7)/x. This decreases on [33/16,8/3] and is less than 1/2 at 33/16: sin(33/16)<887/1000.
- For m+n=3, the error is 4 sin³(x)/(3x), decreasing from a value below 1/2 at 33/16.
- For m+n=5, the error is W(x)/x with W=(4/5) sin³(x)(5−4 sin²(x)). It is positive and strictly decreases for x∈[33/16,8/3]. Up to 2π/3, put s=sin x and bound s²≤0.8, |cos x|≤1/2, W>0.9, and x W'≤2.1·4·0.8·0.2/2=0.672. After 2π/3, W itself is decreasing because dW/ds=4s²(3−4s²)≥0 and s decreases. The endpoint values at 33/16 and 21/10 straddle 1/2.

All bounds are strict when x>x_*; the subsequence argument proves the uniform asymptotic upper threshold.

## No earlier uniform window along the primes

For sufficiently large q≡3 mod 4 prime, the ordinary split trace classes 4, 8, 12 are all realized, by the [maximal endomorphism order argument](https://github.com/eliottcassidy2000/math/blob/0eb7b4c74d0c18df48b9cb77d0c4eaf8cb32b0a2/research/lagrange-paley-covariance-square-root-budget.md). Distinct magnitudes belong to distinct fields by the full rational two-torsion lemma. If N/√q tends to c≤0.225, the trace-4 self-pair fails: its limit 1−sinc(8c) is below 1/2. For c∈[0.225,0.5], the traces 4 and 8 fail, since 4 sin³(4c)/(12c) exceeds 1/2 at both endpoints and is unimodal in between. Unimodality follows from the decreasing function x cot x.

For 0.5≤c<x_*/4, use traces 8 and 12. Their limit W(x)/x exceeds 1/2 on [2,x_*). On [2,33/16], W is concave: W''=4s(6−25s²+20s⁴)<0 there, so the minimum of W(x)/x is attained at an endpoint. Both endpoint values exceed 1/2. Beyond 33/16 the monotonicity already proved gives the assertion. Thus any subsequential normalized window strictly below x_*/4 fails on a realized pair, including windows much shorter than √q.

For transparency the elementary interval checks in this proof use the alternating sine series through x^11 (lower) and x^13 (upper), valid at all displayed rational arguments ≤21/10. For example W(x)/x is in (0.5090,0.5091), (0.5026,0.5027), (0.4948,0.4949) at x=2,33/16,21/10 respectively. The coefficient follows by bisection on the characterized root.
