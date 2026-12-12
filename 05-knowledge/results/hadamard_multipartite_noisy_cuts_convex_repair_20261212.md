# Repair noisy multipartite cuts by a convex envelope

**The previous sharp-exponent stability survives noisy degree marks.** For sorted weights x,y in [0,1]^k, retain h distinct proper prefix sums and the power sums through degree d=k−h≥2. If all these readings differ by at most δ then
```
Σ |x_i−y_i| ≤ C(k,h) δ^(1/d).
```
The exponent is still best possible uniformly in the cut patterns. This extends the [exact-cut stability](https://github.com/eliottcassidy2000/math/commit/dca4ee74b225774cef1ac08064fea9b101d4d6bf). There is an explicit repair; it does not need to separate equal or nearly equal parts.

## Put the noisy marks on one convex graph

Let X_j and Y_j be cumulative sums, and interpolate linearly between successive ranks. Both resulting graphs are convex, nondecreasing and one-Lipschitz. Include 0 and k with the h marked knots, and suppose |X_j−Y_j|≤η at each of these knots.

For a marked knot j, pick any supporting slope g of Y there, with 0≤g≤1. It lies between the adjacent marked-knot secant slopes of Y, assigning lower limit 0 at the left endpoint and upper limit 1 at the right endpoint. Replacing the marked ordinates by X changes each such secant by at most 2η, since the vertical change at either endpoint is at most η and the horizontal span is at least one. Clip g to the X secant interval; call the resulting slope g_j. It differs from g by at most 2η. The line ℓ_j(t)=X_j+g_j(t−j) lies below all the prescribed X ordinates at the other knots, because their polygonal interpolant is convex. On the whole interval it also satisfies
```
ℓ_j(t) ≤ Y(t)+η+2η|t−j| ≤ Y(t)+(2k+1)η,
```
by the original Y supporting line.

Now take the pointwise maximum
```
Z(t)=max(Y(t)−η, ℓ_j(t) over all marked knots).
```
This remains convex, nondecreasing and one-Lipschitz. It matches the X ordinate at every marked knot, including Z(0)=0, and is within (2k+1)η of Y everywhere. Consequently z_i=Z(i)−Z(i−1) is an ordered vector of weights in [0,1], has the correct marked prefix sums and total, and satisfies
```
Σ|z_i−y_i| ≤ 2k(2k+1)η .
```
So the local constraint repair costs only linearly in the error, using the same rank coordinates for every mark.

## Spend the retained moments after repair

For j≤d, the power sum changes from y to z by at most j Σ|z_i−y_i|. Taking η≤δ gives errors O(k²dδ) between the power sums of x and z, now with exact marks. Apply the signed primitive polynomial probe to x,z. Add the linear repair cost to get the claimed bound when 0≤δ≤1; larger δ is trivial by bounded weights. The old cluster examples already have exact marks, so allowing noisy marks cannot improve the universal exponent. If the original input is low clique counts and maximum degree sums rather than power sums and prefix sums, Newton identities and the relation degree score = rX_k−X_r give the same conclusion with dimension-dependent constants.

This is a finite convex gluing rule: prefix values may be noisy, but the slopes are allowed to move only inside [0,1], and no independent re-sorting of the marked blocks is required.
