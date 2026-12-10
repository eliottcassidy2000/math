# A Pollock quintic pencil can lose reality only once

For two disjoint centered integer quintets A,B with equal square and cube sums, assume here that each list has five distinct entries. Their monic root polynomials P,Q satisfy Q−P=L, an affine function by Newton's identities. The pencil P_t=P+tL, 0≤t≤1, has either five distinct real roots throughout or exactly one open interval with three real roots and one nonreal conjugate pair. In the latter case there is a simple double root at each endpoint of the bad interval.

This dichotomy is recognizable **by rational arithmetic without solving a quintic**. If L is constant, no interval is lost. Otherwise put r=−L(0)/L' and t_* = −P'(r)/L'. The interval is lost if and only if
```
0<t_*<1  and  P(r)P''(r)>0.
```
This works without a shared pair sum or entry, complementing the [fixed-cube integer estimate](https://github.com/eliottcassidy2000/math/commit/d0910c62ea333fe0031333d1043e161128fc3c99). It provides a continuous geometric certificate for the [five order cells](https://github.com/eliottcassidy2000/math/commit/0f17334d96355c18d2910dc494dadda8d206b382), not a new global collision count.

## Only one extremum can lose its sign

The four derivative roots of both P and Q are simple by Rolle and degree. Their common second derivative has three distinct real roots. On the four open strips formed by these three points each endpoint derivative has one zero. The signs of the endpoint derivatives at the three strip boundaries agree, since those signs alternate in a fixed way for every monic quartic with four distinct real roots. The same signs hold along the entire derivative pencil, by affine interpolation of the values. Thus its derivative has exactly one zero c_i(t) in each strip, smoothly depending on t, and P''(c_i(t)) never vanishes.

For the critical value E_i(t)=P_t(c_i(t)),
```
E_i'(t)=L(c_i(t)),      E_i''(t)=−(L')²/P''(c_i(t)).
```
At each endpoint, a local maximum of P_t is positive and a local minimum is negative. A bad-sign interval is therefore possible only if E_i' vanishes in (0,1). With L nonconstant, this requires c_i(t)=r, and r belongs to at most one derivative strip. Thus only that critical value can fail. It is strictly convex if the critical point is a local maximum, strictly concave if it is a local minimum. At the only candidate parameter t_* its value is P(r), which is nonzero by disjointness (P(r)=0 and L(r)=0 would be a shared root). So a wrong sign there gives precisely two crossings, both transverse; the others never change sign. The wrong-sign condition is exactly P(r)P''(r)>0. This proves the claim, including the number of real roots and the two simple zero crossings of the discriminant. At either crossing P'' is nonzero and the parameter derivative L is nonzero, so the two roots split with a nondegenerate square-root branch.

## Why the lost interval is the doubled order block

A real point x cannot be a root at two different parameters: subtracting the two identities would give L(x)=0 and then a shared endpoint root. Thus distinct real-root paths have disjoint ranges, apart from the two meeting at a bad-interval endpoint.

In the no-loss case all five root paths exist over the full interval and are strictly ordered, giving five consecutive opposite-color pairs in the merged endpoint word. For the i-th path oriented from P to Q, its displacement has sign −sign(L)/sign(P_t'), with the latter derivative sign alternating by rank and the former changing at most once across ranks, at r. Consequently the orientation of the successive opposite-color pairs alternates with at most one duplicated orientation.

In the loss case only the two paths adjacent to the offending critical point can meet. At t=0 these two roots both lie on one side of r, and at t=1 both on the other. To see this, the critical point crosses r within its own P'' strip; at either endpoint r has the wrong value sign. Along the interval from the critical point to r the polynomial is strictly monotone, so the adjacent root on that side lies between them. The other adjacent root is on the same side of r as the extremum. This gives exactly one block AABB or BBAA, among otherwise consecutive opposite-color pairs. The three unaffected paths separate their own endpoint pairs from that block by the disjoint-range argument. In particular the affine root r lies strictly between the inner two entries of the doubled block. It can be read directly as a separator in the merged word.

## An exact unmarked example inside the zero-cube shell

Take A=(-27,-8,-5,14,26) and B=(-29,-2,0,2,29). The lists are centered, with square sum 1690 and cube sum zero. They share neither an entry nor a pair sum. The affine perturbation is L(X)=−95760X−393120; its root r=−78/19 separates the doubled block (-8,-5,-2,0) by color. Here t_*≈0.603815 and P(r)P''(r)>0. The sign check needs no numerical root finder:
```python
from fractions import Fraction as F
from itertools import combinations
A=(-27,-8,-5,14,26)
B=(-29,-2,0,2,29)
assert [sum(x**j for x in A) for j in (1,2,3)] == [0,1690,0]
assert [sum(x**j for x in B) for j in (1,2,3)] == [0,1690,0]
assert not set(A)&set(B)
assert not {a+b for a,b in combinations(A,2)} & {a+b for a,b in combinations(B,2)}
r=F(-78,19)
P=lambda x:x**5-845*x**3+99124*x+393120
D=lambda x:5*x**4-2535*x**2+99124
DD=lambda x:20*x**3-5070*x
assert 0 < D(r)/95760 < 1 and P(r)*DD(r)>0
assert -5<r<-2
```
