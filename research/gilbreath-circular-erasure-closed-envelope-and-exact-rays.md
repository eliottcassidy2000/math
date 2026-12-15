# Circular two-batch erasure envelope: closed formula and exact rays

For 2r alternating circular bands with D−1 flagged erasures, the [arc lower bound and diametric upper bound](https://github.com/eliottcassidy2000/math/blob/50a0641481c78b8d6bc8a5542560f6647b9862a3/research/gilbreath-all-circular-orders-two-batch-erasure-asymptotic.md) give the continuous leading coefficient C_r. Here is its closed form, an additive error strictly less than r instead of O(r²), and infinite exact integer subsequences. This uses the unrestricted two-batch erasure model, not just one repeated opening.

Normalize opening size by x=t/D. The lower envelope to minimize is
```
F_r(x) = x+max(0, r(1−x), max_(1≤u<r) ceil(u/2)(1−ux/r)).
```
Even u is dominated by u−1. For odd u=2h−1 the full affine line is
```
L_h(x)=h + x(1−h(2h−1)/r),    1≤h≤floor(r/2).
```
Neighboring lines intersect at x=r/(4h+1), strictly decreasing in h. In particular none can skip its neighbor along the upper hull. For r≥8 choose h so that
```
h(2h−1) ≤ r ≤ (h+1)(2h+1).
```
When an endpoint equality gives two choices their values agree. The adjacent slopes bracket zero, so the two odd-arc lines meet at a minimum of the arc envelope:
```
x* = r/(4h+1),
C_r = [r+2h(h+1)]/(4h+1).
```
The baseline line x is below this intersection (the common added term is positive there). The all-erased line r−(r−1)x is inactive: x*≥1 for r≥9 (for h≥3 use the left triangular bound; for h=2 inspect 9≤r≤15), while at r=8 its value is 16/9 versus C₈=20/9. Thus the arc minimum is the true minimum. The small cases r=1,…,7 give 1,4/3,3/2,8/5,9/5,2,91/43 by direct comparison of these same lines. At r=7 the all-erased line meets L₂ at x=35/43, while at r=5 the adjacent-pair line and four-band arc meet at x=1, giving the corrected 9/5.

In particular C_r=sqrt(r/2)+1/4+O(r^(−1/2)), sharpening the earlier O(1). Indeed put y=h+1/4 and z=sqrt((r−3/8)/2). Then the exact closed formula reads
```
C_r = 1/4 + z + (y−z)^2/(2y).
```
The bracket condition on h gives y−z=O(1).

## Round the opening *up by whole diametric copies*

Let x* minimize the envelope and issue exactly ceil(x*D/r) copies of **each** of the r diametric cut types. This makes the opened size t' at least x*D and less than x*D+r, and there is no unequal-type rounding. On any branch with u unknown types, at least u t'/r erasures have been spent. The known semicircles constrain the survivors to an arc with at most u+1 bands when any type is known; if none is known, use the full-circle fixed matching. The same fixed finishing matching as in the original comparison therefore costs at most the nonincreasing residual-budget part of D F_r(t'/D). Since that part is no larger than at x*, the actual optimum T_r(D) satisfies
```
D C_r ≤ T_r(D) < D C_r+r.
```
For r≥8 and D divisible by 4h+1, x*D is already a multiple of r. The upper and lower bounds coincide exactly, giving T_r(D)=D[r+2h(h+1)]/(4h+1). The same rounding statement applies at small r with a chosen rational minimizer and D that makes x*D a multiple of r. This leaves the integer correction on other rays, not the unrestricted leading coefficient, as the remaining finite optimization.
