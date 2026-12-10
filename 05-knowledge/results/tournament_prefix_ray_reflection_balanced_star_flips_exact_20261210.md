# Reflection-balanced star flips have a closed prefix formula

2026-12-10. **Proved in the prefix sector.** This extracts a family where the constraints in [Shannon's joint Laplacian program](tournament_prefix_ray_laplacian_for_simultaneous_signed_edge_flips_20261210.md) can be checked exactly, even when an optimal ray has population zero.

Take r≥5 mask coordinates and flip edges from coordinate 0 to a set A⊆{1,…,r−1}. Assume |A|=k, A is invariant under a↦r−a, and 2(k+1)≤r. The last inequality includes the positive-semidefinite endpoint for even r. Write c_a=1−2a/r. The exact loss of the best prefix coefficient from (r²−1)/24 is
    k/4 − [r/(4(r−2))] Σ_(a in A) c_a².
The optimal cumulative population corrections are q_0=0 and q_a=−c_a/(r−2) on A, zero off A. These determine nonnegative populations x_i=1/r+q_(i+1)−q_i, with cyclic indices.

**Proof.** The minority across intervals holds since k≤(r−1)/2. The linear term in the Laplacian program is g=Dᵀc, which has anchor entry zero by reflection and equals c_a on flipped leaves. Thus it lies in the leaf-difference eigenspace of the star Laplacian, where Lg=g. The Hessian rI−2L is positive semidefinite under the stated condition, since the only larger star eigenvalue is k+1. Therefore q=−g/(r−2) globally minimizes the unconstrained quadratic; the loss is the uniform cost Σ(1−c_a²)/4 minus ||g||²/[2(r−2)].

For feasibility, each selected q_a has magnitude at most (1−2/r)/(r−2)=1/r. Across two consecutive selected leaves, the q difference is positive, exactly 2/[r(r−2)]. Across a transition with one or no selected leaves the lower bound q_(i+1)−q_i≥−1/r follows directly from the magnitude bound. This includes the two wrap incidences at the unselected anchor. Consequently the unconstrained minimum is realized, even in configurations that exhaust a ray population.

At fixed k the formula also orders every reflection-balanced choice: to minimize loss, take the reflection pairs nearest the anchor (largest absolute c_a); to maximize loss, take pairs nearest the midpoint. If r is even and k is odd the midpoint itself must be included and has c=0. For eleven masks, two flips have losses from 1/11 (leaves 1,10) to 49/99 (leaves 5,6); the previously studied leaves 4,7 give 5/11. Four flips have losses from 34/99 (1,2,9,10) to 94/99 (4,5,6,7). These are comparisons of specified transitive-prefix rays, not global optimality claims over non-prefix rays or alternative orders.
