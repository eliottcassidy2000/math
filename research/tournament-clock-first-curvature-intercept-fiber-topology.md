# Adding the intercept does not generally repair the missing first-curvature rank

The [global first-curvature rank](https://github.com/eliottcassidy2000/math/blob/e67dc9842b8e229202d2b9b28d0064739f0f3c63/research/tournament-clock-first-curvature-global-rank-diagonal-anchors.md) counts all linear information about reciprocal pin speeds from that derivative, even with arbitrary positive cost probes on the free sites. The algebraic intercept B(0)=Σ c_j/R_j is a different, nonlinear read. For fixed labeled pins and positive but unboxed unknown R, it has an exact fiber geometry: on a kernel of dimension q it has a unique minimum, and every higher level is a sphere of dimension q−1. In particular one missed linear direction normally leaves **two** plausible labeled vectors, not one.

## Proof by strict positivity of a single probe

Fix a nonempty positive fiber of the first-curvature measurements. It is an open affine slice of the positive orthant. For any fixed positive free-site source, the scalar coefficient is Σ u_j² R_j with every u_j>0 (the physical Green kernel is strictly positive). It is fixed on the slice, hence the positive coordinates are all bounded there. On approaching the relative boundary at least one R_j tends to zero, so
```
 I(R)=Σ_j c_j/R_j
```
tends to infinity. Its Hessian is diagonal with entries 2c_j/R_j³>0. On any nontrivial slice it therefore has a unique interior minimizer R_*. Along each unit ray from R_* in the q-dimensional kernel, I strictly increases after radius zero, from the minimum to infinity at the relative boundary. Consequently every level above the minimum has a unique point on each ray. The radius depends continuously on the ray (indeed smoothly by the nonzero radial derivative), so the level is a smooth radial copy of S^(q−1). At the minimum only R_* remains. For q=0 the curvature data alone already fix R.

This considers all positive candidate speeds. Named box constraints can remove some or all candidates; there is no assertion that both inverse solutions produce a physical fill in another clock.

## A nonreflection alias on a four-pin bridge

For a symmetric Dirichlet bridge of four pins between two free sites, its straight-line Green interpolation vectors are proportional to (5−j,j) at pin positions j=1,2,3,4. Their squared products are quadratic polynomials of j. Thus the direction
```
 d=(-1,3,−3,1)
```
is exactly the one-dimensional kernel: it kills every degree-two polynomial in j. This is a marked finite difference, not a reflection operation. Start at reciprocal speeds R=(1,2,3,4) with uniform costs. The derivative of I(R+t d) at t=0 is 1−3/4+3/9−1/16>0, so t=0 is not the minimum. There is exactly one other positive vector on this line with the same intercept and the same complete first-curvature read. It is not the reflected vector (4,3,2,1), which does not lie on the line. The higher resolvent, rather than the intercept alone, is doing genuine identification work.
