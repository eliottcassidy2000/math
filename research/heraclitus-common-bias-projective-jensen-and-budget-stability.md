# Quantitative projective curvature for the common-bias clock

Extend [Euler's second variation on fixed budget phases](https://github.com/eliottcassidy2000/math/blob/6aa6c9508a205e307e27599aadae06913b157ad8/research/tournament-common-bias-budget-exact-second-variation.md) and the [affine-phase classification](https://github.com/eliottcassidy2000/math/blob/9dc4a37c2ef3a29bd64acfb8cfd30e0e5b87d1da/research/tournament-common-bias-budget-affine-phase-and-analytic-shoulders.md). The bound works across phase boundaries and certifies how close a nearly fastest allocation is to the optimum.

Let A be the n-bond symmetric Dirichlet matrix with diagonal d=r+l, neighbor entries −c=−sqrt(rl), r,l>0; put a=λ_min(A), M=λ_max(A). For speeds s in the closed positive box [L,U]^n, let λ(s)=λ_min(K_s), K_s=A^(1/2)diag(s)A^(1/2). Define

    C = a² L² (c/d)^(2n−2) / (n² U⁵ M),
    G(s,z)=||s||²||z||²−(s⋅z)² = Σ_{i<j}(s_i z_j−s_j z_i)².

For every t∈[0,1],

    λ((1−t)s+tz) − (1−t)λ(s) − tλ(z) ≥ C t(1−t) G(s,z).

The constant is deliberately uniform rather than optimal; the vanishing criterion is exact for interior t.

## Proof

At w=s+t(z−s), write h=z−s, let e be the normalized ground vector of K_w, g=A^(1/2)e, and v=diag(w)g. The transformed equation is A v=λ diag(w)^(-1)v. Its ground line is simple and strictly positive (the congruent symmetric tridiagonal matrix has negative neighboring entries and is irreducible). Choose that sign. The recurrence (d−λ/w_i)v_i=c(v_{i−1}+v_{i+1}), with zero exterior values, gives v_i≥(c/d)v_j for adjacent j: the left coefficient is at most d. Since ||g||≥sqrt(a), max v_i≥L sqrt(a/n), hence

    min g_i ≥ (L/U) sqrt(a/n) (c/d)^(n−1) =: m.

Put D=A^(1/2)diag(h)A^(1/2). Ordinary simple-eigenvalue differentiation, expanded on all higher orthonormal eigenvectors, gives −λ''≥2||(I−eeᵀ)De||²/(UM): every higher eigenvalue minus λ is at most UM. Also K_w e=λe; thus distance from De to span(e) equals

    min_b ||A^(1/2)diag(g)(h−b w)|| ≥ sqrt(a) m dist(h,span(w)).

The squared last distance is G(s,z)/||w||², since the area of (w,h) is constant along the segment. Use ||w||²≤nU²; the result is −λ''≥2 C G(s,z). Apply concavity to λ(w)−C t(1−t)G(s,z). Proportional allocations make λ exactly linear by homogeneity; nonproportional ones have G>0. For n=1 the determinant is zero and the statement reduces to linearity.

## Budget consequences without smooth-phase hypotheses

For a linear budget Σ s_i=B, let s* be the box-constrained optimizer. The midpoint of another feasible allocation z and s* is feasible, so

    λ(s*)−λ(z) ≥ (C/2) G(s*,z) ≥ (C B²/(2n)) ||s*−z||².

The last step projects s* onto the constant vector, perpendicular to h=z−s*. Thus a certified absolute gap error ε gives a speed error at most sqrt(2nε/(CB²)), even when the optimizer lies at a fully saturated corner. The same interpolation gives a lower bound on the deficit of the *optimal value curve* at intermediate linear budgets in terms of G of the two endpoint optimizers, without following the active sets. For power budgets with the same floors and caps the speed interpolation remains admissible at the interpolated budget because the cost is convex and λ increases coordinatewise, so the same lower bound holds (additional curvature from spending slack is not estimated here).

The `G` statistic is the squared norm of the matrix of two-column minors: a rank-one equality test with an explicit price for deviation, rather than a new statement about tournament Hamilton counts. Sanity check: 20,000 deterministic two-bond box trials against the closed-form quadratic eigenvalue; the proof above, not the floating check, certifies the bound.
