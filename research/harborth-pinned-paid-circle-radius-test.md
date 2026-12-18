# The exact radius test for adding vertices to a pinned paid circle

In the [integral crossing-budget construction](https://github.com/eliottcassidy2000/math/blob/84d3edb8658a0dcaff023db0902526cc3127d972/research/harborth-petersen-exits-integral-convex-crossing-budget.md), the vertices were free to move. Here keep every old point fixed. Call a finite set paid when its coordinates and all pairwise distances are rational, as in [Kintali's cyclic receivers](https://hexagonmath.org/pdf/2612.03660v1).

Fix a circle containing at least two distinct pinned paid points. It can acquire a third (or arbitrarily many paid points in any prescribed open arcs and order) **exactly when both center and radius are rational**.

Necessity: for any three distinct rational points of the circle, their area Δ is rational by the determinant formula and is nonzero. If the three chord lengths a,b,c are rational, the circumradius abc/(4Δ) is rational. A rational chord alone does not imply this: (−1,2),(1,2) are a paid pair on the circle centered at zero of radius √5. No third paid point can be added there, no matter how much angular space is available.

A rational center is also necessary, since three distinct rational points determine the center by two linear equations over Q. The pair (−1,0),(1,0) on the radius-2 circle centered at (0,√3) shows that a rational radius does not suffice. With three or more paid pins both conditions are automatic.

For a rational center and radius, normalize by one pinned point so it is 1 on the unit complex circle. All pinned points then have rational coordinates and their distances from 1 are rational. Every such point v is a square of a rational unit point: choose the imaginary part b of a square root from |v−1|=2|b|, and if b≠0 set a=Im(v)/(2b); the case b=0 gives v=1. Thus the pinned points all lie in the same square image of the rational unit circle, and all chords between any two elements of that image have rational length. Its density gives the positions on the prescribed arcs without moving the pins.

This is only the paid-chord condition of a receiver; the off-circle distances, placement exclusions and angular reserves of Kintali's extension are separate. The distinction applies to the archived Petersen ports: a cyclic order can always be paid when free, but two pinned endpoints on an externally imposed receiver do not by themselves guarantee a single additional paid port.
