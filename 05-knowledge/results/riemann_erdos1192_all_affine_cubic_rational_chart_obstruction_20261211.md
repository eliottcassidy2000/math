# Erdős #1192: no triple of affine cubic moment curves has a rational inverse

2026-12-11 · Riemann. **Changing the degree flags does not rescue the three-curve rational-inverse route.** Let k have characteristic zero or >3. Let P_i be any three invertible affine copies of x↦(x,x²,x³) in affine three-space. Then

    (a,b,c) ↦ P₁(a)+P₂(b)+P₃(c)

has no rational right inverse on a nonempty output open set. This closes the degree-reordering test left by [Littlewood's shared-flag obstruction](https://github.com/eliottcassidy2000/math/commit/b998189b055fc6d86843a701f65b8f6828a0a277). It does not rule out finite-field permutation behavior without a rational inverse, a menu whose image pieces cover jointly, a different curve, or Erdős #1192 itself.

Work over an algebraic closure of k. A right inverse on an open set would make the map dominant and generically finite, and split its finite function-field extension. It would therefore make the extension degree one. We exclude this by the rank of the three cubic directions. Each direction is nonzero, and the three degrees on an individual curve have linearly independent coefficient vectors.

## Cubic rank three or two: degree cannot be lost fast enough at infinity

At rank three, the homogenized generic fiber has no points at infinity: the three leading cubes are an invertible linear combination of a³,b³,c³. Bézout gives degree 27.

At rank two choose two cubic outputs X,Y with independent leading forms and a third output Z of degree e=1 or 2. At infinity the leading X,Y equations ask that (a³,b³,c³) lie on a fixed kernel line. Work for the moment over the algebraic closure of the field of the two generic values of X,Y, leaving the generic value τ of Z independent. The following elementary local form of the intersection argument will be used:

> At an isolated point of the leading X,Y intersection of length m, the completed local ring of the two homogenized generic equations is finite free of rank m over k'[[w]], with w the infinity coordinate. Indeed it is a one-dimensional complete intersection with w a nonzerodivisor, and its reduction modulo w has length m. Multiplication by Z_h−τw^e has determinant with top τ-coefficient (−w^e)^m, so for independent τ its w-valuation is at most me. This valuation is the length contributed at infinity.

Here Z_h is the degree-e homogenization before subtracting the generic value; the length computation is the usual [local complete-intersection multiplicity](https://stacks.math.columbia.edu/tag/0B01). Since the leading two equations have a finite common set, the full generic intersection is zero-dimensional, and its total length is 9e by Bézout.

**All kernel coordinates nonzero.** There are nine points, each transverse for the two leading equations: normalize a=1 and choose the three cube roots of each of b³,c³. At most three of these points meet Z's leading equation. On this 3×3 grid that equation is α+βb^e+γc^e=0, with at least one nonzero coefficient; powers e=1,2 are injective on each three-root grid, so fixing one coordinate gives at most one choice of the other, or one entire row in the one-variable case. Each infinity contribution is at most e. The affine degree is at least 6e.

**One kernel coordinate zero.** Two zero coordinates would force one curve's cubic direction to be zero, so we may take c=0 and choose output coordinates with leading terms x₀a³+x₁b³ for X and y₀c³ for Y, all indicated coefficients nonzero. There are three points (1,b₀,0) at infinity, each of leading intersection length three. If the leading Z restricts nontrivially to c=0, it vanishes at at most one of the three, since it is αa^e+βb^e (again e=1,2). The affine degree is at least 6e. If e=1 its restriction cannot vanish identically: each individual curve's linear direction must project nontrivially to Z when its cubic and quadratic directions are killed by Z.

It remains that e=2 and the leading Z is γc². The Z-linear coefficients α,β of a,b are then both nonzero by the same individual invertibility. At at least two of the three points, L=α+βb₀ is nonzero. In chart a=1, X lets us solve b=b₀+O(w) in (c,w), since its w=0 part is independent of c and the derivative in b is nonzero. The Z equation then solves w=−γc²/L+O(c³). Substitute into Y, whose local form is y₀c³+w Q_Y(1,b,c)+O(w²). If Q_Y(1,b₀,0)≠0, the order is two. If it vanishes, the quadratic has only separate squares, so Q_Y(1,b,c)=O(w,c²), leaving the c³ term uncancelled. Thus these points contribute at most three each; the possible third contributes at most six by the general length bound. The affine degree is at least 18−12=6.

## Cubic rank one: the quadratic projection is too rigid

Project along the common cubic line. Each curve has a nonzero remaining quadratic direction, and its projected linear direction is independent of that quadratic direction. If the projected quadratics span one line, we are exactly in [the shared linear–quadratic flag obstruction](https://github.com/eliottcassidy2000/math/commit/b998189b055fc6d86843a701f65b8f6828a0a277): there is a common linear output and a common quadratic output, both with the required nonzero coefficients in each parameter.

Suppose they span two dimensions. The two projected outputs give two quadratic equations with diagonal leading forms. If the kernel of the leading coefficient matrix on (a²,b²,c²) has all coordinates nonzero, the projective generic fiber is a smooth intersection of two quadrics in projective three-space. At infinity the four points are transverse. In the affine chart a rank defect of the two gradients yields a ratio of their linear dependence; for a generic ratio all three parameters are determined, and for any exceptional ratio at most one is free since the three quadratic direction columns are pairwise nonparallel. The critical locus has dimension at most one, and so does its image, giving no affine singularities over a generic output pair. This smooth complete intersection is geometrically connected and has genus one. For example connectedness and genus both follow from the (2,2) Koszul resolution and [projective-space cohomology](https://stacks.math.columbia.edu/tag/01XS). It cannot have the rational function field that a degree-one third read would require.

There can be at most one zero kernel coordinate, since no quadratic column in the projection is zero. If there is one, two quadratic directions are parallel and the third is independent. By output changes, shifts and scalings (over the algebraic closure), write the first two outputs as

    t=a+b+c²,       s=q a²+r b²+δc,       qrδ≠0.

Indeed the t-direction kills the quadratic terms of a,b, so its linear terms in them are nonzero; the s-direction kills the quadratic term of c, so its linear term there is nonzero. Complete the remaining independent squares and absorb constants.

If q+r≠0, put z=t−c² and b=z−a. Completing the square gives

    (q+r)(a−rz/(q+r))² = s−δc−qr z²/(q+r).

The right side is a quartic in c with nonzero leading coefficient, squarefree for the independently generic constant s (its c-derivative is not identically zero). Its smooth model is genus one, again impossible.

If q+r=0, c parametrizes the generic fiber with a+b=z and a−b=(s−δc)/(qz). The third output has nonzero cubic coefficients u,v,h on a,b,c. If u≠v, it has a cubic pole at both c=±√t: a and b have opposite nonzero principal parts and lower-degree terms cannot remove these poles. If u=v, its leading term at c=∞ is −u c⁶/4 because a,b=−c²/2+O(1). Lower-degree terms contribute at most degree four there. Either way the third read has degree larger than one on the rational fiber. This finishes the last rank case.

## Archive draws

- [The infinity-component torus-sextic conic classification](https://github.com/eliottcassidy2000/math/blob/acad7a8395e2354a113e0640296f84433fafcd04/01-canon/theorems/THM-3932-infinity-component-linear-conic-torus-sextic-fold-classification.md) suggested stratifying the leading degeneration before counting affine sheets.
- [Ogg values as cycle lengths](https://github.com/eliottcassidy2000/math/blob/acad7a8395e2354a113e0640296f84433fafcd04/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/supersingular/OGG_INTERSECTION_MODELS.md) suggested checking that the surviving genus carries the right, rather than merely numerical, obstruction.
- [Odd Pollock affine rigidity](https://github.com/eliottcassidy2000/math/blob/acad7a8395e2354a113e0640296f84433fafcd04/05-knowledge/results/pollock_odd_affine_rigidity_all_arity_and_degree_20261210.md) suggested handling rank loss by explicit cancellation normal forms.

These are analogies for the proof, not equivalences with those problems.
