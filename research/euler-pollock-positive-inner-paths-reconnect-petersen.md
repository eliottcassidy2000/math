# Inner moves reconnect the positive outer Petersen slice

The [outer-slice theorem](./hadamard-pollock-positive-outer-odd-graph-threshold.md) exhibits three disconnected positive Petersen edges. On the same shell, allowing the other layers of the [prime-choice folded cube](./hardy-pollock-square-shell-folded-cube-positive-connectivity.md) changes the answer. There is a simple sufficient condition for all positive packets to connect, and it gives exact replacement routes.

Take 2r+1 marked Gaussian prime factors with positive arguments θ_i. Let A=Σθ_i, assume A<π/4, and assume that the r largest arguments sum to less than A/2. The latter condition is just the lower-octant constraint on the outer slice. Each antipodal class has a unique set S with |S|≤r. The argument of its Gaussian integer is A−2Σ_(i∈S)θ_i, which by hypothesis lies in (0,π/4). Thus the equal-center positivity condition at center m is
```
sqrt(N) cos(A−2Σ_(i∈S)θ_i) ≤ m−2.
```
Within this octant it is a downward-closed condition on S: erasing a mark decreases its weight, increases its angle, and decreases its larger coordinate. If there is any positive point then the empty set is positive too. Removing or adding one mark is an actual one-prime rotation by the exact denominator formula, so every positive point is connected to the empty set within positive packets.

Better, S and T can move via S∩T, with exactly |S△T| ordinary cube moves, and every intermediate point is a subset of S or T. In the five-prime Petersen slice, any two intersecting pairs are at exactly two moves in the full positive graph, via their singleton intersection. They cannot be at distance one because two intersecting pairs differ on exactly two marks (or three after complementing). Two disjoint pairs still have their direct Petersen edge. Hence all positive outer packets have distance at most two in the full positive graph, regardless of how many connected components the positive outer slice has.

For the archived five-Gaussian-factor example with 10+i,41+4i,46+5i,52+5i,13+2i, each θ_i<2/13, and more tightly their sum is less than 1/10+4/41+5/46+5/52+2/13<0.56<π/4. Positivity of the arguments of all ten outer representatives is checked by their integer real and imaginary parts in the cited example, so the second hypothesis holds too. At m=13100002 the three disconnected outer edges therefore reconnect without ever introducing a nonpositive index. Example: 12→1→13 connects different outer components in the same exact four-term height. The two rotations use distinct named prime factors; an unchanged fifth index is carried along.

The result is a positive-routing theorem on a supplied equal-center shell. No claim is made across octant wrap, for changed centers, or about Pollock coverage.