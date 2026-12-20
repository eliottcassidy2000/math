# The diamond displacement envelope saturates at one third

[Gauss's limiting diamond displacement law](https://github.com/eliottcassidy2000/math/blob/20f2c44573ea2e8b2bfd8870202c1f3b97d80aa0/research/gauss-erdos935-diamond-sharp-grid-displacement.md) minimizes the relative quadratic excess
\[
 H_d(t)=\frac{(t+d)^3}{t^2}+\frac{(1-t-d)^3}{(1-t)^2}-1,\qquad 0<t\le1-d .
\]
The global minimum has an exact phase transition. For \(0<d<1/3\), let \(s\in(0,1/3)\) be the unique solution of
\[
 d=\frac{3s(1-s^2)}{2(1+3s^2)} .
\]
The optimizer is \(t=(1+s)/2\), and the excess is \(27s^2(1-s^4)/(1+3s^2)^3\). For \(1/3\le d<1\) the optimizer is \(t=1-d\) and the excess is \((1-d)^{-2}-1\): the shorter end block collapses. The threshold budget is \(5/4\) in relative excess. Above it, a budget \(\varepsilon\) permits limiting displacement exactly \(1-(1+\varepsilon)^{-1/2}\).

## Why the second stationary point cannot win

With \(s=2t-1\), write \(H_d/d^2=12/(1-s^2)-16ds/(1-s^2)^2\). Its derivative has the sign of \(h(s)-d\), where \(h(s)=3s(1-s^2)/(2(1+3s^2))\). It is negative for \(s\le0\). On the positive axis the sign of \(h'\) is the sign of \(1-6s^2-3s^4\), so \(h\) has a single maximum and increases on \([0,1/3]\). At the feasible right endpoint \(b=1-2d>0\),
\[
 h(b)-d=\frac{(1-b)(3b-1)}{2(1+3b^2)}.
\]
For \(d<1/3\) this is positive. Thus the derivative goes negative to positive at the unique interior minimum, even if the interval includes a descending part of \(h\). For \(1/3\le d<1/2\), the endpoint \(b\le1/3\) is on the increasing branch with \(h(b)\le d\), so the minimum is at the endpoint. If \(d\ge1/2\) all feasible \(s\) are nonpositive. Substitution gives the two stated formulas.

The minimum is continuously differentiable at \(d=1/3\), with derivative \(27/4\), but is not twice differentiable there. On the interior branch the envelope derivative is \(36s/(1+3s^2)^2\); its derivative with respect to \(s\) vanishes at \(s=1/3\), while \(h'(1/3)=1/4\). Thus the left second derivative is zero, versus \(243/8\) on the saturated side.

## Finite \(M\) in the reported-center model

For [freely reported quadratic reconstruction centers](https://github.com/eliottcassidy2000/math/blob/b32bae6bd1dcda1567bbac2f73c7b03ea8e5f17b/research/erdos-935-diamond-metric-pinned-center-cost.md), the same expression gives an exact finite-bank test for moving at least one center by \(d\). Minimize \(H_d(t)\) on the feasible midpoint grid \(t=(i-\tfrac12)/M\le1-d\). Reflection covers displacement to the left. For fixed \(t\), the cost increases with \(d>0\), by convexity and its minimum at \(d=0\). Hence imposing displacement at least \(d\) has the same optimum as imposing equality at some rank. The derivative argument shows that only the two feasible grid neighbors of the continuous optimizer need be checked (one if the optimizer is outside the feasible midpoint grid). This exact finite statement does not assume the reconstruction values are centroids. Gauss's limiting interpretation does use centroids, and the two-block construction attains the same continuum envelope there. Neither statement is an estimate for actual prime starts.
