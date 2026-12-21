# The quadratic radical layer has three different 3-adic determinant laws

Extend [Erdős's first-radical-layer determinant tails](https://github.com/eliottcassidy2000/math/commit/f6f6d1df79a2a308d99c14a6149041cf60150a2d) and the [mod-3 rank census](https://github.com/eliottcassidy2000/math/commit/ec15fefb23a65dcc0b658cc69a2fc721f5836cbe) for the split nine-point group. Let f have independent Haar coefficients in Z₃[C₃×C₃], and condition on a **fixed** residue f mod 3 of radical order two. Let q(X,Y) be its nonzero quadratic part in the augmentation variables. Set A=f(1,1) and r=A/3 mod 3, which is uniform. Write X,Y,Z below for independent geometric valuations with Pr(X≥k)=3^(−k).

| Quadratic type | Condition on r | Exact law for v₃ det M_f |
|---|---|---|
| Rank one, nonzero value c | r=−c | 9 exactly |
| Rank one | r=0 | 11+X+Y |
| Rank one | r=c | 12+J+Σ X_i, with the cubic test below |
| Rank two, split | r≠0 | 10+X |
| Rank two, split | r=0 | 12+X+Y+Z |
| Rank two, anisotropic | r=0 | 10+X |
| Rank two, anisotropic | r≠0 | 11+X+Y |

In particular the probability of **exactly 10** is 0, 4/9, 2/9 in the three types respectively. Rank one has mass 1/3 at 9; neither rank-two type has any mass there. This refines the determinant comparison across places, not the rank of an elliptic curve or a tensor-price bound.

## Why these are the actual Haar laws

Put π=ζ₃−1. In the four nontrivial character orbits use projective directions (1,0),(0,1),(1,1),(1,−1) over F₃. Because the nonzero field scalars are ±1, q has a well-defined value on each projective direction. All four character evaluations have valuation at least two in π, and their leading coefficient at π² is q(d)−r. Indeed π²=−3ζ₃, so the constant A contributes −A/3 while the linear coefficient of f vanishes mod 3. Thus an ordinary direction contributes exactly 2 to the determinant's valuation, while an exceptional direction q(d)=r contributes at least 3. The augmentation contributes 1 when r≠0 and 2 plus a geometric valuation when r=0.

If there are one or two exceptional directions, their higher digits are independent Haar after conditioning even on the full augmentation A. Choose group coordinates so those directions are coordinate axes (two distinct projective directions are linearly independent). In u=x−1, v=y−1 coordinates, 3u and 3u² vary their coefficients freely under the fixed mod-3 residue and fixed augmentation. At the first character they generate π³Z₃[ζ₃] and at the second they vanish. The analogous 3v and 3v² control the other character independently. Here 1,π is an integral basis, and 3π is a uniformizer-cube times a unit. This proves independent geometric excesses and also makes them independent of the remaining augmentation depth. The norm contribution of a ramified character orbit equals its π-valuation, as in the first-layer proof. The rank-one branch with three exceptional directions requires a separate cubic test below.

Finally the projective values of q are {0,c,c,c} in rank one, {0,0,1,−1} for a split rank-two form, and {1,1,−1,−1} for an anisotropic rank-two form. For the latter two, the normal forms XY and X²+Y² suffice up to scale and invertible change of variables. Counting matches q(d)=r gives every branch in the table. This is an exact conditional calculation, not a fit to the lower tails.

## The three-exception branch: the cubic coefficient is the missing mark

For rank one choose generators so q=cY². Its exceptional projective directions at r=c are (t,1) for t∈F₃. In the canonical polynomial basis 0≤deg_u,deg_v≤2, let κ be the mod-3 coefficient of u²v in the fixed residue slice in these coordinates. Then the previous “at least 12” has the exact refinement
```
v₃ det M_f = 12 + J + X₁+⋯+X_J,
J = # roots of κt² + U t + V on F₃,
U,V independent uniform F₃.
```
Conditional on J the geometric variables are independent with the same tail as above. If κ=0 the probabilities for J=0,1,3 are 2/9,6/9,1/9. If κ≠0 then J=0,1,2 are equiprobable. In particular the depth-12 mass on this augmentation branch is 2/9 or 1/3; the quadratic rank alone cannot see it.

To prove it, expand at u=ζ₃^t−1=tπ+O(π²), v=π. On these three directions the π² term vanishes; the cubic monomials contribute κt² plus a linear term. The fixed quadratic term c v² contributes no t-dependent cubic correction, and the augmentation contributes just a constant. The free 3u and 3v directions vary the linear and constant π³ coefficients independently, even with A fixed. These give the uniform U,V. For the subsequent digits consider the allowed perturbations
```
3u², 3uv, 3v², 3u²v, 3uv², 3v³.
```
All have zero augmentation, preserve the mod-3 slice, and vanish at π³ on the exceptional directions. In (π⁴O)^3 / 3(π⁴O)^3 for O=Z₃[ζ₃], their two diagonal blocks at levels π⁴ and π⁵ are the evaluation of t²,t,1 on the three distinct t. This Vandermonde matrix is invertible over F₃. The six perturbations therefore generate all of (π⁴O)^3 over Z₃. Conditional Haar in those three coordinates is product Haar even after fixing the π³ coefficients. Each root costs one additional unit plus an independent geometric valuation. The root probabilities are a count of the nine affine polynomials for κ=0, and a discriminant count for κ≠0.
