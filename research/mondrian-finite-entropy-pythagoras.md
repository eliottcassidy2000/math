# Exact finite entropy splitting across the two Mondrian axes

The [differential log-Pythagoras law](https://github.com/eliottcassidy2000/math/commit/76b35c699018fb66a38adfe3ca4ec296b9ea75f2) has an exact finite counterpart. Take two positive realizations on the same directed contact graph with fixed terminal width W, having width potentials w=dx, w'=dx' and conserved height flows h,h'. Products here are entrywise. Put A=wh, A'=w'h', and define the cross packets B=w'h and C=wh'. For any positive vectors define unnormalized relative entropy by D(P||Q)=Σ_e[P_e log(P_e/Q_e)−P_e+Q_e].

Then
```
D(A||A') = D(A||B) + D(A||C)
D(A'||A) = D(A'||B) + D(A'||C).
```
Indeed summation by parts gives Σ B=Σ A and Σ C=Σ A', since w,w' have the same terminal potentials. Pointwise BC=AA', so the logarithms split exactly. The linear terms cancel using these total-mass equalities. Swapping the realizations proves the reverse equality. No shared total tile area is required. If the totals do coincide, dividing all four packets by the common mass gives the ordinary probability relative entropy identities.

Both terms of either decomposition are nonnegative, since t−1−log t≥0 for t>0. From the first line alone an individual tile obeys
```
A_e · (q−1−log q) ≤ D(A||A')
```
for q=w'_e/w_e or q=h'_e/h_e. This pins each axis's multiplicative distortion via a one-variable convex function without linearizing. The identities apply to any two conserved solutions, even before a dual embedding is used to realize them as rectangles.

Finally q−1−log q=(log q)^2/2+O((log q)^3) near one. Expanding the finite identity to second order recovers exactly the marked differential squared-log decomposition. The sum of the cross products is therefore the finite bookkeeping step connecting incidence conservation to that local geometry, not an assumption that log-width and log-height increments are exactly orthogonal along a finite move.
