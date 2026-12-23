# Self-converse ternary decorations: critical square-root spine and exact growth constants

Cycle 54/223, 000039 (source protocol excluded; manifest title only). Extend the [converse ternary decoration identity B=x/(1−T(x²))](https://github.com/eliottcassidy2000/math/commit/b7f771712f886f92f901d948265d8f76faf92036) to the infinite tree object.

Write T(x)=x A(y), B(x)=x D(y), y=x². The coefficient index k counts internal nodes (2k+1 leaves). Then
A(y)=1+y(A(y)^3+2A(y³))/3,
D(y)=1/(1−y A(y²)).
A counts cyclically ordered full ternary trees, D those fixed by converse. D has a literal unique fixed spine: every node on it has a pair of converse side trees.

## Dominant singularities
Let r be the radius of A. Plane ternary trees bound A above coefficientwise (radius 4/27); the simpler equation a=1+(y/3)a³ bounds it below (radius 4/9), so 0<r<1. For real y approaching r, A is bounded by sqrt(3/y) from its equation. The subordinate A(y³) is analytic around r. Differentiating shows
(1−y A(y)²) A'(y) = (A(y)^3+2A(y³))/3+2y³ A'(y³)>0.
By nonnegative coefficients and Pringsheim, the radius must be a singularity; if the derivative factor remained nonzero, the implicit function would continue analytically. Hence a=A(r)=1/sqrt(r), and
1/sqrt(r)=3/2+r A(r³).
Define K=(a³+2A(r³))/3+2r³ A'(r³), c=sqrt(K/a)>0. The analytic implicit double-root expansion gives
A(y)=a−c sqrt(1−y/r)+O(1−y/r).
No other point on |y|=r is singular: series converges absolutely there, and since its constant and linear coefficients are positive, |A(y)|<a whenever y≠r on that circle. The implicit derivative is thus nonzero, and the subordinate term is analytic. The local square-root expansion supplies a slit analytic domain.

Let R=sqrt(r), d=sqrt(2)Rc. Since R A(R²)=1, the geometric spine denominator vanishes EXACTLY at the inherited branch singularity, not before it. Indeed |y A(y²)|<1 for |y|<R. On |y|=R equality in modulus can occur only at y=±R, and at −R the denominator is 2. Therefore near y=R
D(y)=d^(−1)(1−y/R)^(−1/2)+O(1),
whereas near −R it has only an ordinary bounded square-root branch. Using [Flajolet–Odlyzko singularity transfer](https://epubs.siam.org/doi/10.1137/0403019),
[y^k]A ~ c/(2sqrt(pi)) · r^(−k) k^(−3/2),
[y^k]D ~ 1/(d sqrt(pi)) · R^(−k) k^(−1/2).
The converse fraction among these ternary decorations is ~ 2 k R^k/(dc): exponentially rarer, but with a factor k from the fixed-spine singularity. This differs from the Gaussian-in-n fraction for all tournaments.

Numerical evaluations of the implicit equations (not certified intervals): r≈0.3042184090746465, R≈0.5515599777672837, c≈1.2276166646556685, d≈0.9575699714377301. Ordinary growth base per internal node ≈3.2871120556; self-converse base ≈1.8130394523, its genuine square root.

## Critical spine length
Mark the number L of internal nodes on the fixed spine by u. D(y,u)=1/(1−u y A(y²)). In the uniform self-converse decoration of k internal nodes the j-th factorial moment is the coefficient ratio obtained from
∂_u^j D(y,u)|_(u=1)=j! Q(y)^j/(1−Q(y))^(j+1), Q=y A(y²).
Transfer at R yields
E[(L)_j]/k^(j/2) → j! sqrt(pi)/(d^j Γ((j+1)/2)) = (2/d)^j Γ(1+j/2).
The other singularity at −R contributes lower order, and there are no other boundary zeros. These are the moments of (2/d)sqrt(E), E standard exponential; the Rayleigh law is moment-determinate. Uniform moment boundedness gives tightness and moment convergence, so
Pr(L/sqrt(k)>x) → exp(−d²x²/4), x≥0.
Mean ≈1.85099147 sqrt(k), variance ≈0.936164975 k. A reflected ternary tree is therefore neither a full ternary walk nor a fixed finite spine: the self-converse mark induces an exact diffusive-scale spine with paired decorations. This gives a concrete continuous/discrete transition of the actual recursively pruned tournament trees.

## Archive joins
- [Triangle-free ternary symmetry thresholds 3 and 9](https://github.com/eliottcassidy2000/math/commit/64f7d8f9aebff2b6bf496b4bc698aa407be0fbd9): fixed symmetry geometry depends on actual tree branches.
- [Minimal Pollock triadic obstructions 6,10,14,…](https://github.com/eliottcassidy2000/math/commit/404b3a4426dddc337cdc3eb8cb30943a47fe0af5): exact recursive support depth is distinct from a raw cardinality bound.
- [Matching excursions square-root collision scale](https://github.com/eliottcassidy2000/math/commit/7ec928abed329aabe5f231fe527854cb197ac79e): another physical square-root threshold, but here it arises from critical composition and not pair-mixing independence.
Independently of the rest of A000568: this is the canonical cyclic-triangle decoration family, not the unsolved general core census or a Pollock/Collatz proof.