# A simplex-face lower bound for the actual nested derivative budget

Use the [source-specific nested row estimate](https://github.com/eliottcassidy2000/math/blob/e9363f613e7c1ac14dd23089eb7b1388f5e75c1a/research/absolute_shtuka_abc_actual_box_nested_derivative_profile_integrated_budget_20261215.md). Suppose its option 2δ<γ+1 holds, so all monomials of weighted degree at most L=2δ lie in the original box. If the d eliminated directions have weights w_i>0, the improved budget is
`Θ(L)=Σ_{x∈N^d_0}(L−Σ_i w_i x_i)_+`.
The simplex volume alone gives the leading term. The following uniform bound includes every coordinate face:
`Θ(L) ≥ Σ_{S⊆[d]} 2^(−(d−|S|)) L^(|S|+1) / ((|S|+1)! ∏_{i∈S}w_i)`.
In particular the codimension-one term alone improves the leading volume estimate by the relative amount (d+1)Σ_i w_i/(2L).

Proof: for any convex nonnegative, compactly supported function f on [0,∞), integration on intervals [j,j+1] is at most the trapezoid average. Sum to obtain Σ_{j≥0}f(j)≥∫f+f(0)/2. The hinge (L−Σ w_i x_i)_+ is convex separately in each variable. Fixing another variable at zero, integrating it, or summing with nonnegative weights preserves the required convexity. Iterate the one-dimensional inequality in each direction. The integral on face S is precisely L^(|S|+1)/((|S|+1)!∏_{i∈S}w_i), by scaling to the unit simplex. No asymptotic or error term is used. For d=1 and L/w integral this bound is exact.

This pays only the downstream derivative budget for the same determinant and same layout. It assumes the source permits the all-rows cutoff L and it does not optimize the final ABC constants or require new admissible reads.
