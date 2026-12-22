# The cubic carry-length constant is at least 4.2589

Let L_min(r) be the shortest unrestricted signed 81/64 carry collision at the first possible moment with r vanishing digit Hasse marks. Replacing the Fejér-tail estimate in [Euler's cubic bound](https://github.com/eliottcassidy2000/math/blob/62aed93ef74729d09f902aa443468c168600eab2/research/principia-critical-marked-carry-length-cubic-lower.md) by exact Legendre mass gives

    liminf L_min(r)/r^3 >= (125/353) log(17)/log(81/64) > 4.2589.

This is a lower bound only, not a bound on a pinned phase or a matching upper bound.

## Integer prefix
Use Euler's notation: b=17^r, D=17b+65, d_j=b-y_j. The recurrence gives d_j≥−3, d_j≤(65/17)((81/64)^j−1), and e_j≥17b−81d_j−192. Thus, for any fixed κ<τ=log(17)/log(81/64), uniformly on j<κr we have e_j/D≥1−o(1). If that prefix exhausts the word the zeroth mark fails. Euler's finite cubic bound also guarantees that A=(L−1)/m²→∞ for m=floor((r+1)/2).

## Endpoint kernel
Let P_k be the Legendre polynomial normalized by P_k(1)=1, and define
```text
Q_m(x) = sum_(k=0)^(m-1) (2k+1) P_k(1−2x)/m².
```
Its square has degree at most 2m−2<r and is thus an allowed nonnegative test sampled at x=j/(L−1). By Legendre orthogonality its integral over [0,1] is exactly 1/m². The discrete total is A+O(1): indeed integration by parts and orthogonality against P_k'' give integral_(−1)^1 (P_k')²=k(k+1), using P_k'(1)=k(k+1)/2 and parity at −1. Hence ||Q_m'||_2≤√2 m by the triangle inequality and ||Q_m||_2=1/m, so the variation of Q_m² is at most 2√2. A Riemann sum differs from the integral by the variation times the mesh; the extra endpoint is bounded (Q_m(1) is an alternating sum of weights of absolute sum one). These are standard [Legendre/kernel formulas](https://dlmf.nist.gov/18.2#v); the next paragraph gives a direct coefficient proof of the needed scaling limit.

For fixed c, uniformly in 0≤v≤c,
```text
Q_m(v/m²) → F(v) = sum_(j≥0) (−v)^j/[j!(j+1)!].
```
In the shifted [Legendre expansion](https://dlmf.nist.gov/18.5#iii), the coefficient at x^j is (−1)^j(k+j)!/[(k−j)!(j!)²], zero if k<j. After scaling and averaging over k, each fixed coefficient tends in magnitude to integral_0^1 2t^(2j+1) dt/(j!)² = 1/[j!(j+1)!]. The coefficients before averaging are bounded by 4^j/(j!)² in the scaled variable, summably on bounded intervals, giving uniform convergence.

For c=353/500 the alternating series gives F(v) ≥ 1−v/2+v²/12−v³/144 >0 for v≤c. Squaring and integrating the polynomial gives a rational value greater than 1/2:
```python
from fractions import Fraction as F
c=F(353,500)
p=[F(1),-F(1,2),F(1,12),-F(1,144)]
assert sum(x*y*c**(i+j+1)/(i+j+1)
           for i,x in enumerate(p) for j,y in enumerate(p)) > F(1,2)
```
Consequently the probes with j≤cA carry a strict majority of the discrete total mass as r→∞, since their normalized mass tends to integral_0^c F(v)^2 dv and the full mass is A+O(1). If cA≤floor(κr)−1 these probes are in the nearly +D prefix. Even allowing all other digits to be −D cannot make the weighted sum zero. Hence cA>floor(κr)−1 for all sufficiently large r. Dividing by r³, m/r→1/2 and letting κ↑τ gives τ/(4c), the constant above.
