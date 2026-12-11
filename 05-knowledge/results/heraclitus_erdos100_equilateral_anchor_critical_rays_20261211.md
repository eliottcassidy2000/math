# Erdős #100: the critical equilateral anchor forces three outward rays

Extends the [two short edge cone argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797032402682039), where the bounded-core estimate diverges when the two cones meet at their boundary, and the [short-edge distance alphabet argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797032350367819). The old [triangular-grid draw](https://github.com/eliottcassidy2000/math/commit/6694aab138f5443087a26e1d64bf0868157b6c0c) suggests using all three anchor directions rather than choosing a pair.

Let the distinct positive interpoint distances be at least one apart, and the shortest distance also at least one. Suppose the finite planar configuration contains a marked equilateral triangle of side (1\le d<2). Write (D) for the diameter and (n) for the number of points.

**Result.** At every fixed (d<2), all but (O_d(1)) points are on the three perpendicular bisectors of the anchor, and (n\le(3/2)D+O_d(1)). At the critical side (d=2/\sqrt3), outside a disk containing at most six points there are just **three rays pointing toward the anchor vertices**, and
```
n ≤ (sqrt(3)/2) D + 17/2 .
```
In particular the strong bound (D\ge n-1) holds in the critical-anchor class for (n\ge57). No restriction on the rest of the configuration other than distance separation is used. This does not prove the general problem.

## A bounded core for every d<2

Take the centroid as the origin, put (r=|x|), and write ρ=(d/(2\sqrt3)) for the distance to each edge midpoint (m). For each edge unit vector (e) the endpoint distance difference satisfies
```
||x-a| - |x-b|| = 2d |x·e| / (|x-a|+|x-b|)
                 ≤ d |x·e| / |x-m|.
```
Among three unoriented axes 60° apart, at least one is 60° or more from the unoriented direction of (x); hence for that edge |(x\cdot e)|\(\le r/2\). If (x) is off all bisectors its corresponding difference is at least one. Using |(x-m)|\(\ge r-\rho\) shows (r\le R_0=\rho/(1-d/2)). Consequently every point outside the larger disk of radius \(max(R_0,2\rho)\) is on a bisector and beyond the circumcircle. The disk contains at most the square of (1+2\max(R_0,2\rho)) points by packing disjoint disks of radius (1/2).

## Why only three rays survive at the critical side

On the bisector of the edge opposite vertex (A), choose the ray opposite (A). The midpoints of the two edges through (A) have a strictly negative projection onto that ray: their projection on the ray toward (A) is ρ/2. Thus for a nonzero point on the opposite ray, the distance to either of those midpoints is strictly greater than (r), while |(x\cdot e)|(=\sqrt3 r/2). At (d=2/\sqrt3), the last displayed upper bound on the difference is strictly less than one and strictly positive. This violates separation. By symmetry all three opposite rays are forbidden. At this (d), ρ=1/3 and (R_0=(3+\sqrt3)/6>2\rho), with ((1+2R_0)^2<7), so there are at most six core points.

## Charge two distances per exterior point on each ray

On a bisector ray beyond the circumcircle, denote by (U(r)) the distance to the single opposite anchor vertex and by (V(r)) the common distance to the other two. Both are strictly increasing as functions of (r), and (U(r)=r\pm2\rho) on a fixed ray. For actual points on the ray the two distances differ by at least one and strictly less than (d): the equality case of the reverse triangle inequality would require collinearity with two anchor vertices, which is impossible there. If a cross-coincidence (U(r')=V(r)) occurred on the same ray, its two points would be a distance
```
|r'-r| = |U(r')-U(r)| = |V(r)-U(r)| ∈ [1,d)
```
apart. This distance is distinct from the anchor distance (d<2) but less than one away from it, impossible. Thus if the outermost radius on the ray is (R_i), it contributes (2n_i) distinct distance labels in [0,(R_i+2\rho)], so (2n_i\le R_i+2\rho+1). No separation between labels contributed by *different* rays is assumed.

For six rays, opposite pairs have sum of outermost radii at most (D). Radius zero for an unoccupied ray is valid since the centroid belongs to the convex hull. This proves the first linear bound. At criticality the three allowed rays are 120° apart. Every pair of outermost points satisfies (D^2\ge R_i^2+R_j^2+R_iR_j\ge3(R_i+R_j)^2/4), so (\sum R_i\le\sqrt3D). Add the three label bounds, use (2\rho=2/3), and add the six core points to get the stated constant.
