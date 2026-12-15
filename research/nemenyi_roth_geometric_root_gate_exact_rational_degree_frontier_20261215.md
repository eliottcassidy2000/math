# Exact rational degree frontier for the geometric Roth root correction

Let f=1+t+⋯+t^d, m=d+1, N=p−1, and g=gcd(m,N), with p>3d+3. The [geometric carry comparison](https://github.com/eliottcassidy2000/math/blob/5af08a4372fffb8f0b4922027332e14fd7981f17/research/roth_geometric_repaired_derivative_exact_root_gate_degree_20261215.md) finds a root correction C on F_p^×: equal to m/(t−1) on the g−1 roots of f and zero elsewhere. Its polynomial degree is exactly p−2 when g>1. Allowing a rational representative P/Q with Q nonvanishing on the **entire** unit torus gives this sharper frontier:

| Root parameter | Denominator degree cap | Least numerator degree |
|---|---:|---:|
| g≥4 | 0 or 1 | p−2 |
| g≥4 | 2 through g−2 | p−3 |
| g≥4 | g−1 or more | p−g |
| g=3 | 0 | p−2 |
| g=3 | 1 or more | p−3 |
| g=2 | any | p−2 |

For g=1 the correction is zero. Thus a denominator can save numerator degree but cannot remove the main p-scale cost when g is bounded. Evaluating only the selected nonroot does not incur this cost.

## Divisibility and the denominator condition

Put R=(t^g−1)/(t−1) and W=(t^N−1)/R. Since Q is a unit at every torus point, P vanishes at every nonroot and hence is W A for some polynomial A. This forces deg P≥p−g. For each root r of R, differentiating t^N−1 gives W(r)=−(r−1)/g. The condition on Q is exactly
    
    Q ≡ −(t−1)² A/(mg)    (mod R).

For deg A=0 and g≥4, any Q with degree <g−1 must equal a scalar times (t−1)², and therefore is not a unit at 1. Degree g−1 attains the minimum: take A=−mg and Q=(t−1)²+cR. Each nonroot t forbids at most one c, and the number of these points is p−g<p, so some c works. At the roots Q is already a unit. For g=3, (t−1)²≡−3t mod R gives a linear unit and a constant cannot work; for g=2 one nonzero constant meets the single root condition.

## The intermediate degree

Assume g≥4 and deg Q<g−1. If deg A≤g−4, the congruence is an actual polynomial equality, and 1 is a zero of Q. Thus deg A≥g−3 or deg P≥p−3. At equality, adding one multiple of R is necessary to remove the zero at 1. Divisibility of Q−bR by (t−1)² for a scalar b gives

    Q′(1)/Q(1) = R′(1)/R(1) = (g−1)/2.

A torus-unit polynomial of degree at most one is constant or a multiple of t, with logarithmic derivative at 1 equal to 0 or 1. Neither is allowed. A quadratic suffices: take Q=1+((g−1)/2)(t−1)+a(t−1)² and choose a to make its discriminant a nonsquare. With b=1/R(1), the double root condition determines A of degree exactly g−3 by division. This realizes p−3. For denominator caps zero and one, the polynomial numerator of degree p−2 from the known polynomial case gives the sharp bound after the preceding exclusions.

If p>3d+2g, the same frontier applies to the **whole** geometric derivative for denominator caps at most g−1: its polynomial nonroot part is −(m²−1)t f(t)^3, so adding its product with Q to the gate numerator cannot change the degree ≥p−g. At p=31,m=5 the optimal numerator degrees are 29,28,26 at denominator caps 0,2,4 respectively. A direct check of the smallest-numerator construction on 75 prime/divisor pairs agreed on every slope.

This separates three notions: an admitted fixed nonroot mark, one polynomial on the whole unit torus, and one rational function with a denominator certified nonzero on that torus. The rational construction chooses its denominator over the residue field at the given p. It is not a weight-preserving row of the released terminal comparison or a cross-prime descent.
