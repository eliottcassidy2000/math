# The first finite-size correction of a random Ferrers completion histogram

[Hadamard’s Fibonacci classification](https://github.com/eliottcassidy2000/math/tree/747aa7b5ba8ccd1f63d55222338071a9c1a8b6a9/05-knowledge/results/tournament_unmarked_rank_completion_fibonacci_profiles_20261210) identifies the complete histogram; the [central cut analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796941599023399) explains why almost all random first tiles give the same leading rank law. At the first correction scale that histogram is not constant. Its natural rescaling converges to a nonconstant law of finite mean and **infinite second moment**. The finite-board variance is exactly linear to leading order.

Let n=2m. Fix the seam equal to 1 on the diagonal, choose the strictly upper tile uniformly over F_Q, and then fill the strictly lower triangle uniformly and independently. Let δ=n−rank. Define the first size correction of the unmarked histogram by

    D_m = Q^m/(Q−1) · [E(Q^δ | upper tile) − (2−Q^(−m))].

Here 2−Q^(−m) is the expectation of kernel size for a uniform full m×m square. As m→∞,

    E D_m = [1−(1+2m(Q−1)) Q^(−m)]/(Q−1),
    Var D_m = 2m + O_Q(1).

The limiting variable has mean 1/(Q−1) and infinite second moment. This is a marked-board law, not an assertion of the same variance after transporting to uniform unmarked tournament isomorphism classes.

## A direct kernel count reveals the exact correction

Let R_j=rank U_[1,j]×[j+1,2m], and let E_j be the block on the same rows and columns j,…,2m, including the seam entry 1 at (j,j). Define F_j to indicate that E_j's first column lies in the span of its other columns. Define G_j to indicate that E_j's last row lies in the span of its other rows. The rank equations are

    rank E_j = R_j+1−F_j = R_(j−1)+1−G_j.

For a nonzero kernel vector with first nonzero coordinate at j, the fixed equations on rows 1,…,j specify that the tail solves the NE block equation with right side minus c times the actual first column of E_j, where c≠0. This is soluble precisely when F_j=1, and then there are (Q−1)Q^(2m−j−R_j) vectors passing these fixed rows. The independent lower tile forces all later equations with probability Q^(−(2m−j)), since every later row contains one fresh entry multiplied by c. Consequently

    E(Q^δ | U) = 1+(Q−1) Σ_j F_j Q^(−R_j).

The rank equations imply the following by the four possibilities for F_j,G_j:

    (Q−1)F_j Q^(−R_j)
      = Q^(−R_(j−1))−Q^(−R_j)+(Q−1)G_j Q^(−R_(j−1)).

Telescoping on the left half gives S_- = Σ_(j≤m) X_j, X_j=G_j Q^(m−R_(j−1)), and S_+ = Σ_(j>m) Y_j, Y_j=F_j Q^(m−R_j), with h=m−R_m:

    D_m = S_-+S_+ + (1−Q^h)/(Q−1).                           (1)

These marks test the actual row and column at the seam. A bare increase or decrease in the unaugmented cut rank does not suffice. Reversal and transpose exchange the two sums.

For the exact mean, average over both tiles. A kernel vector with at least two nonzero coordinates has probability Q^(−2m) of satisfying the independent row equations. A one-coordinate vector cannot pass the fixed diagonal. Therefore E(Q^δ)=2−[1+2m(Q−1)]Q^(−2m), giving the displayed mean.

## The critical variance

Put i=j−1<m, r=R_i, and h_i=i−r. Condition on all previous rows. The new row in E_j has first coordinate 1 and otherwise uniform independent entries. If the first column of the old cut matrix is zero, G_j=0. Otherwise the old span contains exactly Q^(r−1) rows with first coordinate 1. With c=2m−i columns the conditional probability of G_j=1 is then Q^(r−c). Thus E[X_j | previous rows]≤Q^(i−m) and

    E X_j² = E[Q^h_i · 1_(old first column nonzero)].

Here E Q^h_i=1+(Q^i−1)Q^(−(2m−i)) by counting the left kernel of a uniform rectangle. On the excluded event (probability Q^(−i)), the remaining rectangle has 2m−i−1≥i columns, so its first kernel moment is bounded. More generally all fixed moments E Q^(a h_i) are bounded uniformly for i≤m: group ordered a-tuples of left kernel vectors by span dimension t; the count before imposing the matrix is O_(a,Q)(Q^(i t)), and their annihilation probability is Q^(−t(2m−i)). Thus the diagonal sum is m+O_Q(1). The same-half cross terms are O_Q(1), by conditioning the later X_j on its previous rows and summing the geometric mean bounds. By reflection the right half has the same second moment.

For the cross terms condition on the rank of the actual middle matrix U_[1,m]×[m+1,2m]. Its row and column spans are then independent uniform subspaces by separate invertible row and column operations. The left sum uses only its column span and the independent tile on indices ≤m, while the right sum uses only its row span and the independent tile on indices >m. They are independent given h. Their conditional means are O_Q(Q^h). For the right sum this follows by repeating the kernel-solution count at j=m+l. Write each candidate vector as a fixed 1 at j, preceded by zeros, and a tail v of length m−l. Then Y_j is Q^l times the number of solutions to the first j equations. Every such nonzero vector belongs to the central kernel with probability (Q^h−1)/(Q^m−1). The next l−1 rows kill it independently with probability Q^(−(l−1)). The j-th row kills it with probability 1/Q if v≠0, and never if v=0, since the seam is 1. Therefore

    E[Y_(m+l) | h] = (Q^(m−l)−1)(Q^h−1)/(Q^m−1).

Summing in l gives O_Q(Q^h), and reflection gives the same estimate on the left. Since E Q^(2h) is bounded, the left/right cross terms and the cross terms with the final term in (1) are all O_Q(1). This proves the variance asymptotic.

## Limit and failure of its second moment

For a fixed H the marked data on cuts m−H,…,m+H converge jointly. Use the shared core on rows ≤m−H and columns >m+H, a uniform square of size m−H. Condition on its rank r; its nullity is tight and converges by the usual rank count from full-rank factorizations. Change basis within the two far blocks to put the core in the form diag(I_r,0). The two rectangular blocks to the at most 2H middle vertices remain independent uniform matrices. Eliminating the r pivots subtracts from the center block a product D_1 B_1, with inner dimension r. Conditional on B_1 having full column rank, D_1 B_1 is uniform on the entire center block, independently of the residual rectangular entries. That rank event has probability tending to one for fixed H, as r→∞. The conditional finite residual chart (including the seam marks after this subtraction) therefore converges at each fixed core nullity. Cuts and comparison marks are read from this chart after removing r common pivots. This proves the finite-window convergence without treating a seam mark as a cut-rank increment.

The contribution of X_j farther than H from center has expectation O_Q(Q^(−H)), uniformly in m, and the same is true for Y_j by reflection. This gives a limiting version of (1) and convergence in law and in mean, by truncation and bounded moments for any fixed central window. For a left summand at each fixed distance from center its limiting second moment is at least one: in the displayed exact second moment, the probability of the excluded zero column tends to zero, and E Q^h_i≥1. Passage to the limit is justified by the bounded higher rectangle moments and the same finite-window comparison. The nonnegative limiting left sum consequently has infinite second moment, by monotone convergence. Adding a nonnegative right sum and the central correction, which has finite second moment, cannot remove that divergence. Thus a typical histogram is exponentially close in the original kernel observable, but its first rescaled correction is not controlled in L². Rare outer seam events retain information hidden by a typical-cut description.
