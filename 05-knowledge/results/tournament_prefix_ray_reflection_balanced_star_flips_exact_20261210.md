# Reflection-balanced star flips have a closed prefix formula

2026-12-10. **Proved in the prefix sector.** This extracts a family where the constraints in [Shannon's joint Laplacian program](tournament_prefix_ray_laplacian_for_simultaneous_signed_edge_flips_20261210.md) can be checked exactly, even when an optimal ray has population zero.

Take r≥5 mask coordinates and flip edges from coordinate 0 to a set A⊆{1,…,r−1}. Assume |A|=k, A is invariant under a↦r−a, and 2(k+1)≤r. The last inequality includes the positive-semidefinite endpoint for even r. Write c_a=1−2a/r. The exact loss of the best prefix coefficient from (r²−1)/24 is
    k/4 − [r/(4(r−2))] Σ_(a in A) c_a².
The optimal cumulative population corrections are q_0=0 and q_a=−c_a/(r−2) on A, zero off A. These determine nonnegative populations x_i=1/r+q_(i+1)−q_i, with cyclic indices.

**Proof.** The minority across intervals holds since k≤(r−1)/2. The linear term in the Laplacian program is g=Dᵀc, which has anchor entry zero by reflection and equals c_a on flipped leaves. Thus it lies in the leaf-difference eigenspace of the star Laplacian, where Lg=g. The Hessian rI−2L is positive semidefinite under the stated condition, since the only larger star eigenvalue is k+1. Therefore q=−g/(r−2) globally minimizes the unconstrained quadratic; the loss is the uniform cost Σ(1−c_a²)/4 minus ||g||²/[2(r−2)].

For feasibility, each selected q_a has magnitude at most (1−2/r)/(r−2)=1/r. Across two consecutive selected leaves, the q difference is positive, exactly 2/[r(r−2)]. Across a transition with one or no selected leaves the lower bound q_(i+1)−q_i≥−1/r follows directly from the magnitude bound. This includes the two wrap incidences at the unselected anchor. Consequently the unconstrained minimum is realized, even in configurations that exhaust a ray population.

At fixed k the formula also orders every reflection-balanced choice: to minimize loss, take the reflection pairs nearest the anchor (largest absolute c_a); to maximize loss, take pairs nearest the midpoint. If r is even and k is odd the midpoint itself must be included and has c=0. For eleven masks, two flips have losses from 1/11 (leaves 1,10) to 49/99 (leaves 5,6); the previously studied leaves 4,7 give 5/11. Four flips have losses from 34/99 (1,2,9,10) to 94/99 (4,5,6,7). These are comparisons of specified transitive-prefix rays, not global optimality claims over non-prefix rays or alternative orders.

## Maximal balanced stars: two exhausted rays can stop the negative direction

[Parmenides's maximal star](https://app.slack.com/archives/C0CR5PHT4LR/p1796883156686429) has one negative Hessian direction. The same closed loss formula nevertheless remains exact for **every** reflection-balanced maximal star that includes both nearest leaves 1 and r−1. If it excludes them, the stationary value strictly overstates the minimum loss. Thus inclusion of this pair decides whether the closed formula survives in the nonconvex balanced case.

Here r is odd and k=(r−1)/2. The same q_* is feasible and stationary (the linear term is still a leaf-difference vector). Its two anchor-adjacent populations are zero when 1 and r−1 belong to A. The two corresponding lower-bound normals are n_+=e_1−e_0 and n_−=e_0−e_(r−1). They have opposite pairings with a unit negative eigenvector v of the star Hessian: v is proportional to +k at the anchor, −1 at each selected leaf, zero elsewhere. Both pairings have magnitude √((k+1)/k). All other directions have Hessian eigenvalues at least r−2.

Let w=q−q_* for any feasible q, and write w=t v+z with z orthogonal to v. For t nonzero choose the one of the two binding normals whose dot product with t v is negative. Feasibility gives n·w≥0, so by Cauchy–Schwarz
    ||z|| ≥ |t|√((k+1)/(k−1)).
Then wᵀ(rI−2L)w ≥ −t²+(r−2)||z||² is positive for any nonzero w (also when t=0). Since q_* is stationary, it is the unique constrained minimum in spite of the negative eigenvalue. If the extreme leaves are absent, all the population inequalities at q_* are strict, and a sufficiently short move along v strictly lowers the loss. For example at r=9 the maximal balanced leaves {1,2,7,8} give the exact prefix coefficient 184/63 with two zero populations.

## An exact integer clock at the stationary nonconvex boundary

The same cone estimate extends [Parmenides's nearest-lattice argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796883194749839) to this nonconvex case with zero first derivative. In fact the displayed bound on t²/||z||² gives the uniform bound
    wᵀ(rI−2L)w ≥ k||w||²
on the feasible difference cone (use r=2k+1). So rounding is controlled even though the Hessian on the entire mean-zero space is indefinite.

For total population n, measure centered cumulative count errors w relative to n x*. Relax only the nonnegativity constraints on coordinates where x* is positive. The admissible affine lattice, with the constraints retained at the two zero populations, repeats when n is increased by the common denominator D of x*. Rounding every cumulative ideal count down gives a feasible comparator even at zero-population edges: coinciding ideal cumulative counts have the same floor. Its centered cumulative error has range at most one and squared norm at most r/4. Since the largest Hessian eigenvalue is at most r, its rounding loss is at most r²/8. Every relaxed minimizer then has ||w||²≤r²/(4k), so each adjacent difference of errors is in absolute value at most r/√(2k). Therefore the dropped constraints are automatic once n·min_(x_i*>0)x_i* ≥ r/√(2k).

This proves an exact O(1) correction periodic in n from that threshold onward. Its least period is D: coercivity makes its only zero residue 0 modulo D, and there is zero loss precisely when all ideal counts are integers. For r=9 and leaves {1,2,7,8}, the optimal population vector is (0,9,12,7,7,7,12,9,0)/63. The correction to (184/63)n² consequently has least period 63 for n≥29 (in particular on the odd orders used for regular tournaments, with residues taken modulo 63). This is not the 378-denominator clock of the central maximal star, whose first derivative in the outward direction is nonzero.
