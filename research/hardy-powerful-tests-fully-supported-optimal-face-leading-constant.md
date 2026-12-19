# Exact fractional-cover tail constant when the optimal face is fully supported

For distinct fixed offsets i=1,...,m, write X_i=B₂(n+a_i) for the sitewise powerful part. Take a fixed family of subset tests ∏_{i∈I_j} X_i >= T^(b_j), with fixed positive thresholds b_j. Let A be the incidence matrix and let

    P = {x≥0 : Ax≥b},   τ=min_{x∈P} Σ x_i,   F={x∈P:Σ x_i=τ},
    d=dim F,   W=span(F−F),   V=W^⊥.

Assume F meets the strictly positive orthant. Let J be the constraints that are equalities everywhere on F, and let K={v∈V : (Av)_j>=0 for j∈J}. Use Euclidean volume in F and in V, with zero-dimensional volume equal to 1. In natural density the simultaneous event has the exact equivalent

    C T^(−τ/2) (log T)^d,
    C = 2^(−m) H(1/2,...,1/2) Vol_d(F) ∫_K exp(−Σ v_i/2) dv,

where H is the joint square-carrier correction. This upgrades the [fractional-cover power and log-order result](https://github.com/eliottcassidy2000/math/blob/d8426e9931ab0e07f323417887aaf05d502e3a34/research/erdos367-935-fractional-cover-optimal-face-log-power.md) to an exact constant in the fully supported case.

Conditional on the event, the log-share vector log X/log T tends to **uniform Euclidean volume on F**. Its transverse displacement from the affine space (log T) aff F tends, independently, to the exponential density proportional to exp(−Σ v_i/2) on K. This generalizes the [even-cycle alternating split](https://github.com/eliottcassidy2000/math/blob/da1722db46e95eb73d7a2c3fcde89b381ce91a41/research/hardy-powerful-parts-even-cycle-alternating-tail.md). If some site is zero on all of F, the uniform-volume proof for the continuous carrier still makes sense in the corresponding cone, but the discrete leading constant can retain that site's small values. **No assertion about the discrete constant in that case is made here.**

## Normal and tangential coordinates

In the independent-prime fixed-offset model, extract one square carrier at each site as in the [odd-cycle paper](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md). On a fixed signed register u, the carriers put mass b_i^−2 on X_i=u_i b_i². In the continuous carrier use y_i=log X_i, giving weight 2^(−m)∏√u_i exp(−Σy_i/2)dy. Write y=Lx+v with L=log T, x∈aff F, v∈V; the orthogonal Jacobian is L^d. Then Σy_i=Lτ+Σv_i.

For a point in the relative interior of F, all nonactive inequalities and all coordinate inequalities are strictly slack, by full support. Thus for fixed x,v in the relative interior and normal space respectively, the feasibility indicator tends to 1_F(x) 1_K(v) up to null boundaries. At all L a feasible point has v∈K. For nonzero v in K, the cost Σv_i is strictly positive: perturbing a relative-interior point of F a sufficiently small distance along v stays feasible, and equality of cost would put v in W as well as V. Compactness on the unit sphere gives Σv_i>=c||v|| on K. Also y_i>=0 and Σy_i=Lτ+Σv_i imply ||x|| can be bounded by a constant times 1+||v|| for L>=1. This gives an integrable joint majorant and proves both the factorized constant and the independent limiting marks.

## Discrete carriers and local arithmetic

For fixed u, compare b_i^−2 to integration over its upper unit cell in b_i; the mass ratio is at most 2 in each coordinate, and the tests are coordinate-monotone. With b_i restricted to be at least a fixed K0>=2 the upper/lower unit-cell comparisons are within factors tending to one as K0 tends to infinity. Fixed positive cutoffs on the continuous b_i do not change the main term, by the same dominated convergence. Terms with one b_i<K0 are negligible: after taking the same upper-cell bound, its normalized log coordinate is forced to zero in the limit and that subset has zero relative F-volume under full support. Bounded continuous test functions of the two marks can be transferred on the large-coordinate cells by their vanishing log meshes and compact truncation; on a normal coordinate the per-cell error is O(1/K0), allowed to tend to zero after T. Finally the upper-cell estimate and joint majorant dominate the normalized carrier by a constant times ∏√u_i for all u_i>=1. The absolute h-moment at these weights is finite, so the signed convolution supplies H and passes the marked limits through unchanged.

For the square, F is the segment (u,1−u,u,1−u), and uniform Euclidean length gives the uniform split. One same-parity chord truncates that segment at u=1/2, halving its volume without changing d. In a fixed odd cycle the entire optimal face is one point, so there is no log volume factor.

This is a fixed-pattern natural-density asymptotic. It does not prove a pointwise maximum bound for Erdős #367 or #935.
