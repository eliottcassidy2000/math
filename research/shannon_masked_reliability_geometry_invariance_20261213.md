# Changing the half-perimeter only changes the allowed tilt floor

In the symmetric masked-block [reliability model](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2), let D>1 be the half-perimeter, e the Frobenius error exponent, p the normalized squared-width law, and Z_p(a)=∑p_j^a. After subtracting the common normalization, set
```
G_p(a,e)=[log₂ Z_p(a)+2ea]/(1−a).
R_p(e,D)=(D−1) min_{1/D≤a<1} G_p(a,e) − 2e.
```
This follows exactly by replacing the dual multiplier u with a=(1+u)/(D+u), since D+u=(D−1)/(1−a) and u=(D−1)a/(1−a)−1. At e=0, read the limiting infimum at a=1.

For positive e, the free optimizer (if positive) is the unique solution of e=E_p(a), where E_p(a)=D_KL(p^a/Z_p(a) || p)/2. This follows by differentiation: the sign of ∂_a G_p(a,e) is the sign of e−E_p(a), and E_p decreases strictly for 0<a<1 for nonuniform p. More explicitly ∂_a G_p=(2e−2E_p(a))/(1−a)^2. Thus the actual optimizing tilt is the maximum of the free optimum and 1/D, with the floor chosen if the free optimum is below 0 or unavailable. **All dependence on geometry is a common scale and the tilt floor.**

## Consequences

1. Once both masks are unsaturated, their normalized difference (R_X−R_Y)/(D−1) is exactly independent of D. Any strict crossing in that branch holds at the *same error exponent* for every larger D. The mask normalization here is common, as for equal inner width and square sum.
2. A tangency at a common dual power a* with both Z and its derivative matching lies at the fixed error exponent E_X(a*)=E_Y(a*), for every D>1/a*. This strengthens the [contact-order law](https://github.com/eliottcassidy2000/math/commit/7a70531ebfbfe5d703b14fc71e860d32a5bddc1a) by making its location across geometry explicit. Within the unsaturated branch all local gap coefficients scale by D−1, not just the leading one.
3. For a simple crossing that first enters at a geometric threshold, the moving branch from the [square-root onset](https://github.com/eliottcassidy2000/math/commit/1ccc7beacf5dc885cac182d652edf6865b5170af) is nonincreasing in D for the orientation considered there, and eventually becomes constant if it reaches the both-unsaturated branch. To see this locally and along any straddling branch: at a crossing where X is saturated and Y is free, lowering a_min=1/D only lowers min G_X and leaves min G_Y fixed. In that regime the difference is strictly decreasing in e at a crossing, since u_X=0<u_Y. So increasing D moves the crossing to smaller e. The movement is strict while X's floor binds strictly, and stops when both optimal tilts are free.

There is no analogous claim here about varying the cut-rank data or reproducing the global algebraic estimates of an absolute shtuka.
