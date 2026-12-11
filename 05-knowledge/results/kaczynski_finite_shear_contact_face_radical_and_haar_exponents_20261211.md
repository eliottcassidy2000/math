# Finite-D shear centers by exact face enumeration

2026-12-11. Generalizes [Hadamard's strict-quartet radical](hadamard_compatible_shear_exact_moving_threshold_20261211.md) to arbitrary ties and to positive-dimensional *contact faces* (as opposed to positive-dimensional sets of maximizers). The outcome for a given fixed integral frame is an exact radical and a finite rational certificate. The mass statement below needs nondegenerate faces.

Fix the integral pencil coefficients in the first basis (the arithmetic frame in the compatible regime). Scale both physical coordinates by D^(-1/2). With first two sheared ordinates z0,z1 and horizontal entries x0,x1, the determinant-one condition with negative orientation is F=1, where
```
F=x0 x1 + (x1 z0−x0 z1)/D.
```
For rational D and offsets, all widths and horizontal sign conditions give a rational polytope P at budget 1, and budget T gives TP. The first two chart constraints ensure compactness. If M=max_P F>0, the exact first budget in this frame is 1/sqrt(M). In particular, when an exhaustive finite collection of frames is valid in a budget region, take the smallest of their radicals.

## Exact rational certification even at ties

Enumerate the nonempty faces G of P, including P. On each affine span solve the linear equations requiring the derivative of F to vanish in all tangent directions. Retain the solution set only if it meets the relative interior of that face, tested by linear programming. F has the same value on the entire stationary set in that affine span: on the segment joining any two such stationary points, the derivative vanishes at both ends and is affine in the parameter. Thus the candidate value is rational and can be evaluated at any rational solution to the linear equations, even before the relative-interior test. Every global maximum is stationary in the affine span of its minimal face. Conversely any candidate tested to meet the face has value at most the true maximum. Therefore M is the largest of precisely these finitely many rational candidates. This also handles singular systems and multiple simultaneous winning faces; no genericity assumption is needed for the center.

## Relative Haar exponent at an isolated regular face contact

Suppose a maximizer H lies in the relative interior of a d-dimensional face. Write tangent coordinates y in that face and inward normal coordinates n in the local normal cone C, orthogonal to the face. Suppose the inward first variation is −L(n) with L strictly positive on C except at 0, and the quadratic restriction to the tangent space is strictly negative definite, −Q(y). Local loss is
```
M−F(H+y+n) = L(n)+Q(y)+O(|n|²+|y||n|).
```
The face inequalities are exactly n in C in a neighborhood. At level M−δ, positivity localizes n=O(δ), y=O(sqrt δ). After these scalings, the determinant coarea density near this maximizer is
```
δ^(3−d/2) [ Integral_(n in C,y) δ_Dirac(1−L(n)−Q(y)) dn dy ]
(1+O(sqrt δ)).
```
For instance, integrate first along rays of the normal cone: its normalized L=1 section is compact, and the radial derivative is 1+O(sqrt δ) uniformly after scaling; the remaining tangential integral is bounded on a fixed ellipsoid. Equivalently one can solve the radial equation at fixed y, retaining its positive solution. If the solution changes sign in a strip at Q(y)=1, the strip has O(sqrt δ) volume for d>0 and contributes at most that order to the normalized integral. At d=0 the radial solution is strictly positive. This proves the relative estimate, not just a sublevel-volume prediction.

For the Haar probability multiply by D^(-2) T²/ζ(2) and set δ=M−T^(-2): the scaling z=T Z gives T⁴ in ambient coordinates and T^(-2) in determinant coarea. The normalized basis count has no multiplicity in the one-line-per-chart regime. Sum separate regular maximizing neighborhoods when there are several. The determinant quadratic has signature (2,2), so a negative-definite face tangent has d≤2. Vertex, edge, and two-dimensional contacts give respective exponents 3, 5/2, and 2. This does not assert that every exponent is attained in an integral consecutive bank. If the inward derivative vanishes on part of C or the maximizing set is flat, the radical calculation still applies, but this exponent calculation does not.
