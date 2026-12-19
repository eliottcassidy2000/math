# A sharp convex chamber for the nonconvex strip mass objective

The [strip mass objective is genuinely nonconvex](https://github.com/eliottcassidy2000/math/blob/87dbe5151f1b080010c7db162a6fb54edf283308/research/weil-projective-strip-exact-row-activation-jump.md). Nevertheless there is a sharp uniform range in which ordinary convex certification works, without any interpolation grid. On a fixed positive row support, the exact objective is convex whenever the ratio of the largest to the smallest **slope width** is at most **3+2√2**, and strictly convex in the open chamber. No larger universal ratio has this property, even for rows 1 and 2. This is a local certification device, not a reduction of the full nonconvex strip to one chamber.

## Pairwise second variation

Use the [centered saturated interval program](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md). Take positive fixed capacities c_i=φ(i), masses m_i, half-widths r_i=m_i/(2c_i), Σm_i=1. The label cost 2 Σm_i log i is linear, and the derivative of the slope energy on the simplex is 2U(r_i) up to a common additive constant. For pairwise distinct widths the off-diagonal Hessian entries of this slope energy are log|r_i²−r_j²|. The diagonal entries are
```
2 log(2r_i) + Σ_(j≠i) (c_j/c_i) log((r_i+r_j)/|r_i−r_j|).
```
To differentiate at a moving endpoint, the self potential there is m_i(log(2r_i)−1). For the other row j, differentiating the integration limits in m_j gives half the sum of log distances from the two endpoints. Differentiating the evaluation point in m_i gives the endpoint-potential derivative log((r_i+r_j)/|r_i−r_j|) times c_j/(2c_i). This gives the two displayed entries after the factor of two.

For a tangent v_i=δm_i with Σv_i=0, distribute the diagonal term 2Σlog(2r_i)v_i² across pairs using that zero sum. The exact quadratic form becomes
```
Σ_(i<j) [ b(z_ij)(u²+w²) + 2a(z_ij)u w ],
z_ij=|r_i−r_j|/(r_i+r_j),
u=√(c_j/c_i) v_i,  w=√(c_i/c_j) v_j,
b(z)=−log z,  a(z)=log(z/(1−z²)).
```
Indeed the cross logarithm after redistribution is log((r_i+r_j)|r_i−r_j|/(4r_i r_j)). The two eigenvalues of each pair form are
```
b+a = −log(1−z²),
b−a = log((1−z²)/z²).
```
Thus every pair is positive semidefinite exactly for z≤1/√2, or width ratio at most 3+2√2. The ratio chamber is convex: its defining inequalities r_i≤(3+2√2)r_j are linear in the masses. Along generic line segments the second variation is nonnegative away from finitely many width ties, and the energy is C¹ through a tie, because the only singular term is proportional to (r_i−r_j)² log|r_i−r_j|. Convexity passes to nongeneric segments by continuity. For strict convexity on the open chamber, a nonconstant simplex segment has a pair with unequal width velocities, since all equal velocities would contradict the fixed total mass. That pair has positive curvature away from its isolated tie. Pairs tied identically have equal width velocities, so their pair forms have limit zero along the tangent in question (only the eigenvalue b+a then contributes). This proves strictness, including segments with persistent width ties.

For sharpness take rows 1 and 2, whose capacities both equal 1, and v=(1,−1). The exact second derivative is 2 log((1−z²)/z²), negative as soon as the width ratio exceeds 3+2√2. Conversely a stationary profile inside the convex chamber is the unique minimizer within that chamber. If using a constrained stationary search, this does not justify discarding intervals with more extreme ratios. At the existing two-row fixture, r_1/r_2=2 and z=1/3, recovering curvature 2 log 8.

The [straight-line strip exclusion](https://github.com/eliottcassidy2000/math/blob/543ee12a276196987a477ec228f3ecef7d069441/research/littlewood-projective-first-seven-strip-affine-certificate.md) still covers profiles outside the chamber at those tested heights. The [215-row construction](https://github.com/eliottcassidy2000/math/blob/d95b5d627e3b9ac6b31594386eb6d8b05580278b/research/absolute-shtuka-projective-215-row-half-disk-witness.md) is an explicit upper witness, not asserted to lie in this chamber or be stationary.
