# At a closed gap, second-jet nudges recover the silent masses

[Shannon's curvature variance](./tournament-clock-closed-gap-shear-curvature-variance.md) retains different mass allocations after the scalar return has been fixed. It permits exact **recovery** from closure-preserving perturbations and an explicit **isotonic allocation** for the smallest possible curvature. Both use the second spectral derivative only.

Fix the nonzero-site masses, the dark wave x, λ₀>0, and the scalar multiplier. At each of the k zero sites let u_i=m_i/x_(z_i+1)² be the positive mass in shear units. Closure fixes Σu_i=M. For a single closed reference u^0, let X_i>0 be the wave's weighted squared norm in the i-th gap, let X=ΣX_i, and absorb the reference shears and the known gap means into b_i. If P_i=Σ_(j<i)u_j, with P_1=0 and P_(k+1)=M, then the normalized curvature magnitude has the form
```
 C(u) = C₀ + X Σ_i X_i (b_i−a P_i−mean_X(b−aP))²,   a=λ₀/τ>0.
```
This is exactly the closed-gap variance formula after absorbing the fixed prefix sums of u⁰ into b. On the tangent space Σδu=0, the quadratic part is positive definite: a constant shift of all prefixes would have to vanish at the first prefix, and then every δu_i would vanish.

## k−1 symmetric probes read the entire allocation

For each i<k, perturb the actual unknown u by ±ε(e_i−e_k), within positivity. Both perturbations preserve closure exactly. Since C is quadratic, the signed central difference divided by 2ε is the exact directional derivative, with no higher-order remainder. The k−1 values determine the tangent gradient, and the positive definite, known Hessian maps u−u⁰ bijectively to the gradient difference. Thus they recover every silent mass from second-derivative measurements while the locked return remains scalar at every probe.

If fewer independent central-difference directions are retained, there is a nonzero tangent kernel, so the heterogeneous positive allocations in that kernel cannot be uniquely decoded from those differences alone. Even adding the absolute curvature usually leaves a twofold ambiguity when just one gradient direction is missing: intersect the affine line of compatible measurements with one quadratic level. Positivity can reject a candidate in particular instances.

## Optimal curvature is bounded isotonic regression

Minimize on the closed simplex u_i≥0 to compute the infimum over positive allocations. Introduce a free common offset z and set y_i=P_i+z. Minimizing out z is exactly the weighted mean subtraction. Consequently the minimizer is the unique weighted least-squares projection of the vector b_i/a onto
```
 y_1 ≤ y_2 ≤ … ≤ y_k,     y_k−y_1 ≤ M,
```
with weights X_i. The original mass allocation is recovered by u_i=y_(i+1)−y_i for i<k and u_k=M−(y_k−y_1). This is a single convex monotone regression with a span constraint, not an enumeration over spectral branches.

The variance term vanishes iff b_1/a,…,b_k/a are already nondecreasing with total span at most M. The corresponding allocation is strictly positive precisely when every successive difference is positive and the span is strictly less than M. Otherwise the optimizer on the closed simplex either retains positive variance or lies on its boundary. The maximum curvature over the closed simplex occurs at a vertex (all shear mass at one site); strict convexity excludes a nonvertex maximizer when k>1. For positive masses this is generally a supremum rather than an attained maximum.

These probes keep the phase, mode and scalar monodromy fixed. They read a hidden shear allocation, not the first-order derivative of a mismatched open-gap experiment, and they do not construct an arithmetic shtuka.
