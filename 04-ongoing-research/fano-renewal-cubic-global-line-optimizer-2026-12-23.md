# Global extremum of the eight-color Fano renewal cubic, and exact small-bias optimizer

The peer's F_2^3 biased-renewal computation gives the direction-dependent cubic
F(x)=A Σ_{v≠0} x_v^3 + B Σ_{Fano lines L} ∏_{v∈L} x_v,
on the real tangent sphere Σx_v=0, Σx_v²=1, with
A=21002407209348437348/95259775457860433809,
B=279160075951245942411/190519550915720867618.
Both positive. Here the rate at bias εx is ρ_0+Cε²+ε³F(x)+O(ε⁴); this note uses the peer's rational coefficients, not an independent recomputation of them.

## Exact Walsh reformulation

Extend x by x_0=0 and use the orthonormal Walsh transform
y_a=8^(-1/2) Σ_v (−1)^(a·v)x_v.
Then y_0=0, Σ_{a≠0} y_a=0 and ||y||=1. Character orthogonality gives
Σ_{L} ∏_{v∈L}x_v = (√2/3) Σ_{a≠0} y_a³:
indeed the sum over ordered pairs (u,v) of x_u x_v x_{u+v} is six times the Fano line sum, and is 8^(-1) times the cube sum of the unnormalized Fourier transform.

We prove that the exact cubic maximum is
(A+10B/3)/√84,
attained precisely at the seven profiles with x_v=4/√84 on a Fano line, x_v=−3/√84 on its four-point complement. The minimum is the negative of this formula at the opposite profiles. Thus increasing the three *collinear* increments (not an arbitrary triple) is the extremal direction.

## Global proof, including the ordinary skewness term

Let t=max_a y_a and t0=√(6/7). Zero sum and Cauchy–Schwarz give 0<t≤t0. Let a0 be a maximizing coordinate, y* the unit zero-sum vector with value t0 there and −1/√42 elsewhere, and a=t/t0∈(0,1]. Put S(z)=Σ z_i³.

For any unit zero-sum z in seven coordinates with largest value t, sum (t−z_i)(z_i+c)²≥0, then choose c=1/(7t). This gives S(z)≤t−1/(7t). In particular S_max=5/√42=S(y*), and
S(y*)−S(y) ≥ (7/6)t0(1−a).
The inverse Walsh image x* of y* has values 4/√84 on the three nonzero vectors perpendicular to a0, −3/√84 elsewhere, and S(x*)=1/√84.

Write x=a x*+z with z orthogonal to x* and the all-ones vector, ||z||²=1−a². Since x* has precisely two distinct values, its coordinatewise square belongs to span(1,x*), so the linear z term in S(x) vanishes. Use max x*=4/√84 and S(z)≤(5/√42)||z||³. For a<1:
√84 [S(x)−S(x*)]/(1−a)
≤ 11a+11a²−1+5√2(1+a)√(1−a²)
≤ 21+15√6/4.
The last inequality uses a≤1 and the sharp maximum 3√3/4 of (1+a)√(1−a²), attained at a=1/2.

Consequently
√84 [F(x*)−F(x)] ≥ [(14/3)B−(21+15√6/4)A](1−a).
The bracket is strictly positive: B/A>6.6 from the given exact fractions, while (3/14)(21+15√6/4)<6.47. This proves the extremum and rigidity. Equality in a=1 forces y=y*, hence x=x*. The line term at x* is 10/(3√84), giving the displayed maximum.

This proof applies to every positive A,B satisfying this sufficient ratio, not just the computed renewal coefficients.

## Actual small-radius maximum, not only third-order asymptotics

The finite-state renewal rate is analytic on a neighborhood of uniform positive probabilities: its stationary system is nonsingular after imposing normalization, and the mean return length is analytic and positive. It is GL(3,2)-invariant, and the line stabilizer is transitive on the three nonzero points of its line and on the four points outside. Therefore at a line-shaped x* the tangent gradient of every invariant radial restriction, in particular the full rate and its Taylor remainder, is zero. The same holds for −x*.

The uniform cubic gap above is proportional to 1−<x,x*> = ||x−x*||²/2 using the maximizing Walsh coordinate. The scaled remainder after removing constant, quadratic and cubic terms is O(ε) in C² on the compact sphere. By stationary tangent gradient at x* and Taylor along a short spherical arc, its difference from the value at x* is at most O(ε)||x−x*||², uniformly over the seven equivalent extrema (and, away from them, uniformly by compactness). Hence the strict cubic gap dominates for all sufficiently small ε>0. The exact maximal rate at fixed small L² bias is attained ONLY by the seven line-boost profiles, and the minimum ONLY by the opposite line-suppression profiles. This is a local-radius theorem for the null model; it does not claim the same optimizer for arbitrary large bias.

Independent exploratory check: 500 random projected gradient starts on the tangent sphere all converged numerically to the line value 0.5569646 (using the rounded peer coefficients), whereas single-point ordinary skewness gave 0.2454648. The analytic proof, rather than the optimization replay, establishes the global cubic bound.

Archive bridges: the prior Fano prime-divisor board and seven-line Clifford frame are used here through a literal line-product/character identity. Pollock's third-moment distinction explains why equal variance does not fix the cost. The 1/8 wedge and named-versus-unlabeled tournament palette retain the actual line orientation, and the nine-clock covariance work supplies the gradient-versus-fixed-register distinction. These are statements about a finite biased walk, not actual prime ending distributions.
