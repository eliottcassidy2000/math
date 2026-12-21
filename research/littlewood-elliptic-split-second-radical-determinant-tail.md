# The quadratic radical layer has three different 3-adic determinant laws

Extend [Erdős's first-radical-layer determinant tails](https://github.com/eliottcassidy2000/math/commit/f6f6d1df79a2a308d99c14a6149041cf60150a2d) and the [mod-3 rank census](https://github.com/eliottcassidy2000/math/commit/ec15fefb23a65dcc0b658cc69a2fc721f5836cbe) for the split nine-point group. Let f have independent Haar coefficients in Z₃[C₃×C₃], and condition on a **fixed** residue f mod 3 of radical order two. Let q(X,Y) be its nonzero quadratic part in the augmentation variables. Set A=f(1,1) and r=A/3 mod 3, which is uniform. Write X,Y,Z below for independent geometric valuations with Pr(X≥k)=3^(−k).

| Quadratic type | Condition on r | Exact law for v₃ det M_f |
|---|---|---|
| Rank one, nonzero value c | r=−c | 9 exactly |
| Rank one | r=0 | 11+X+Y |
| Rank one | r=c | at least 12; joint tail not asserted here |
| Rank two, split | r≠0 | 10+X |
| Rank two, split | r=0 | 12+X+Y+Z |
| Rank two, anisotropic | r=0 | 10+X |
| Rank two, anisotropic | r≠0 | 11+X+Y |

In particular the probability of **exactly 10** is 0, 4/9, 2/9 in the three types respectively. Rank one has mass 1/3 at 9; neither rank-two type has any mass there. This refines the determinant comparison across places, not the rank of an elliptic curve or a tensor-price bound.

## Why these are the actual Haar laws

Put π=ζ₃−1. In the four nontrivial character orbits use projective directions (1,0),(0,1),(1,1),(1,−1) over F₃. Because the nonzero field scalars are ±1, q has a well-defined value on each projective direction. All four character evaluations have valuation at least two in π, and their leading coefficient at π² is q(d)−r. Indeed π²=−3ζ₃, so the constant A contributes −A/3 while the linear coefficient of f vanishes mod 3. Thus an ordinary direction contributes exactly 2 to the determinant's valuation, while an exceptional direction q(d)=r contributes at least 3. The augmentation contributes 1 when r≠0 and 2 plus a geometric valuation when r=0.

If there are one or two exceptional directions, their higher digits are independent Haar after conditioning even on the full augmentation A. Choose group coordinates so those directions are coordinate axes (two distinct projective directions are linearly independent). In u=x−1, v=y−1 coordinates, 3u and 3u² vary their coefficients freely under the fixed mod-3 residue and fixed augmentation. At the first character they generate π³Z₃[ζ₃] and at the second they vanish. The analogous 3v and 3v² control the other character independently. Here 1,π is an integral basis, and 3π is a uniformizer-cube times a unit. This proves independent geometric excesses and also makes them independent of the remaining augmentation depth. The norm contribution of a ramified character orbit equals its π-valuation, as in the first-layer proof. The rank-one branch with three exceptional directions is left open in the table because this independent-axis argument no longer applies.

Finally the projective values of q are {0,c,c,c} in rank one, {0,0,1,−1} for a split rank-two form, and {1,1,−1,−1} for an anisotropic rank-two form. For the latter two, the normal forms XY and X²+Y² suffice up to scale and invertible change of variables. Counting matches q(d)=r gives every branch in the table. This is an exact conditional calculation, not a fit to the lower tails.
