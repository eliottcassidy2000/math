# Any consecutive four-pin ambiguity has one exact signed separator

[Euler's next-curvature test](./tournament-clock-four-pin-bridge-next-curvature-separates.md) separates the four-pin line of an unbiased isolated bridge. The same mechanism works for **any four consecutive pins within a longer bridge**, at any common bias, even off center. The two endpoint reads must be weighted by their actual positions rather than simply subtracted.

Normalize the pinned tridiagonal A by its positive off-diagonal magnitude, so off-diagonals are −1 and the diagonal is d≥2. Let G=A⁻¹ and L,U be its left and right endpoint Green columns, with any fixed positive individual normalizations. Let F be the diagonal of reciprocal pinned speeds. The first polarized coefficient reads Lᵀ F L, Lᵀ F U, Uᵀ F U. The next endpoint diagonals are Lᵀ F G F L and Uᵀ F G F U (known overall scalars from the chosen normalizations do not matter).

## The compact four-site direction

On sites a,a+1,a+2,a+3, the line direction invisible to all three first reads is
```
 z = (−1, d²−1, −(d²−1), 1),
```
with zeros outside these four. For d>2 the endpoint shapes are linear combinations of exp(±θj) with 2cosh θ=d, so their three quadratic products have modes exp(±2θj),1. The four-term annihilator is (E−1)(E²−2cosh(2θ)E+1), giving the displayed coefficients (up to orientation). At d=2, the shapes are affine and the third difference kills all degree-two products. The first-read rank is three on four marked sites by the strict endpoint-ratio Vandermonde test, so this is the entire local fiber direction.

Now use the exact Green factorization: to the left of the four sites, G times zL has coefficients proportional to the sum of zLU; to the right they are proportional to the sum of zL². Both are zero, and the same holds at the two extreme sites. Solving A y=zL at these extremes therefore gives
```
 (G zL)_(a+1)=L_a,      (G zL)_(a+2)=−L_(a+3),
```
with all other coordinates zero. The identical statement holds with U. Products such as zL here are coordinatewise. Thus even though the endpoint Green functions extend over the whole bridge, the second-read variation sees only two named middle pins.

## A signed separator with positive constant slope

Put
```
 P=L_a L_(a+1),   Q=L_(a+2)L_(a+3),
 P'=U_a U_(a+1),  Q'=U_(a+2)U_(a+3),
 κ=(P+Q)/(P'+Q').
```
Then choose the signed read
```
 H=Lᵀ F G F L−κ Uᵀ F G F U .
```
Along F+t diag(z), its derivative is exactly
```
 2(P−κP') (F_(a+1)+F_(a+2)).
```
Indeed the Green computation gives separate coefficients P−κP' and κQ'−Q, and the chosen κ makes them equal. The quotient L_j/U_j is strictly decreasing along the bridge, so P/P'>κ>Q/Q'. Since the two middle increments of z cancel, the displayed slope is a strictly positive constant throughout the positive local fiber, irrespective of the exterior speeds and without using the budget intercept.

For a symmetric four-site bridge with reflected endpoint normalizations, κ=1, which recovers the original signed difference. With an off-center window, the new κ is what keeps both middle directions positive. This proves a local four-pin separator, not global injectivity of only two derivative orders when many such directions can vary together.
