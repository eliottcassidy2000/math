# Sharp uniform rounding cost at a prescribed dyadic run cap

For the [aligned shared-shift rounding Gram](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d77950af519cca9061e856de5c002e9e27ab6139/sources/project-zeros-dyadic-rounding-gram-exact-inverse-and-stability.md), prescribe a maximum run length R of consecutive selected dyadic widths. The infimum of the least Gram eigenvalue over **all finite exponent sets** of run cap R is exactly
```
c_R = (9 ε_R/2)/(1+3 ε_R),
```
where ε_R is the first eigenvalue of the R-vertex path form
```
(2/3) Σ_{j=1}^{R−1} (x_{j+1}−x_j)^2 + (2/15)(x_1²+x_R²).
```
For R=1 count both endpoint terms. In particular c₁=2/3, c₂=3/7, and c_R∼3π²/R². The infimum is approached by arbitrarily many blocks of R chosen rungs separated by exactly **one omitted rung**. No ordering or regular-spacing assumption is needed for the lower bound.

## Precision on a nonuniform dyadic chain

Let the selected exponent addresses be t₁<⋯<tₙ, set r_i=2^{−(t_{i+1}−t_i)} and r₀=rₙ=0, and let K_{ij}=2^{−|t_i−t_j|}. The rounded-error Gram is G=(3I−K)/2. The inverse Q=K⁻¹ has energy
```
x₁² + Σ_i (x_{i+1}−r_i x_i)^2/(1−r_i²).
```
To verify the inverse, the lower-triangular map from x to the innovations in this expression turns K into the identity: a later innovation has zero covariance with every earlier coordinate, and its normalized variance is one. Expand the squares and regroup to obtain exactly
```
xᵀ(Q−I/3)x =
 Σ_i [r_i/(1−r_i²)](x_{i+1}−x_i)^2
 + Σ_j [ m(r_{j−1})+m(r_j) ] x_j²,
m(r)=1/(1+r)−2/3.
```
At an internal consecutive edge r=1/2, the conductance is 2/3 and the added mass is zero. At a gap r≤1/4 the mass on **each** adjacent endpoint is at least 2/15. The two outer boundaries have mass 1/3, also at least 2/15. Dropping only the nonnegative gap-edge differences therefore leaves an orthogonal sum of the displayed Robin path forms, one per run.

For run length L≤R, its first eigenvalue is at least ε_R: duplicating a coordinate adds a zero-difference edge, keeps endpoint charges unchanged, and weakly increases the squared norm. Hence λ_min(Q)≥1/3+ε_R. Since K=Q⁻¹ this gives the claimed lower bound for G.

For sharpness choose N runs of length R, with one missing rung between them. Repeat the first eigenvector of the Robin path on all blocks. Its endpoint values are equal because the lowest eigenvector is positive and reflection invariant (the lowest eigenvalue of the irreducible symmetric path is simple). Thus all differences across omitted rungs vanish, and all new pins are exactly 2/15. Only the two external endpoints cost more than the comparison form. Their total penalty stays constant while the squared norm grows linearly in N. The inverse eigenvalue, and therefore the original Gram minimum, tend to the claimed limit.

## Explicit constant and check

Write ε_R=(4/3)(1−cos θ_R). The angle is the smallest positive root
```
cos((R+1)θ/2) = (4/5) cos((R−1)θ/2).
```
This comes from the symmetric cosine eigenvector with ghost value equal to 4/5 of its neighboring endpoint. For an asymptotic estimate, extend the path by four linearly interpolated nodes at each end, continuing to zero at the fifth step. With edge conductance 2/3 the interpolation energy is exactly the Robin term, and the norm increases. In the other direction a Dirichlet test vector on R nodes has stronger endpoint penalty. These comparisons yield
```
(8/3) sin²(π/[2(R+9)]) ≤ ε_R ≤ (8/3) sin²(π/[2(R+1)]).
```
Thus the exact uniform conditioning loss has the **same leading constant** as one long consecutive run, even when there are arbitrarily many runs and highly irregular omitted gaps.

The [Gilbreath run ledger](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) also separates boundary constraints from the interior multiplicity; the [intrinsic Petersen seam](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) uses a quadratic form after isolating the interface; and the [Neményi integral pentagon](https://github.com/eliottcassidy2000/math/blob/6382a7fe948d25449484da66563489f8193bf522/05-knowledge/results/golden_petersen_nemenyi_integral_pentagon_20261209.md) distinguishes coherence from comparison cost. Here it is the positive mass at an omitted rung, rather than a formal gluing relation, that controls the spectral loss.

Scope: this sharpens the shared-law, shared-shift comparison model. It does not show that distinct prime comparisons in the Lean source arise from that model.
