# The first finite-size correction of a random Ferrers completion histogram

[Hadamard’s Fibonacci classification](https://github.com/eliottcassidy2000/math/tree/747aa7b5ba8ccd1f63d55222338071a9c1a8b6a9/05-knowledge/results/tournament_unmarked_rank_completion_fibonacci_profiles_20261210) identifies the complete histogram; the [central cut analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796941599023399) explains why almost all random first tiles give the same leading rank law. At the first correction scale that histogram is not constant. Its natural rescaling converges to a nonconstant law of finite mean and **infinite second moment**. The finite-board variance is exactly linear to leading order.

Let n=2m. Fix the seam equal to 1 on the diagonal, choose the strictly upper tile uniformly over F_Q, and then fill the strictly lower triangle uniformly and independently. Let δ=n−rank. Define the first size correction of the unmarked histogram by

    D_m = Q^m/(Q−1) · [E(Q^δ | upper tile) − (2−Q^(−m))].

Here 2−Q^(−m) is the expectation of kernel size for a uniform full m×m square. As m→∞,

    E D_m = [1−(1+2m(Q−1)) Q^(−m)]/(Q−1),
    Var D_m = 2m + O_Q(1).

The limiting variable has mean 1/(Q−1) and infinite second moment. This is a marked-board law, not an assertion of the same variance after transporting to uniform unmarked tournament isomorphism classes.

## A direct kernel count reveals the exact correction

For cut j let R_j=rank U_[1,j]×[j+1,2m]. From cut j−1 to j first delete future column j, with rank drop D_j in {0,1}, then append row j, with rank rise A_j in {0,1}. Write D_j here for the local drop, not the upper-case indexed observable D_m above; to avoid ambiguity call the local drop d_j below.

For a nonzero kernel vector with first nonzero coordinate at j, the fixed equations on rows 1,…,j are exactly U_[1,j]×[j+1,2m] v = −c e_j, where c≠0. This is soluble precisely when A_j=1 (the last row is independent of earlier rows after deleting column j). In that case there are (Q−1)Q^(2m−j−R_j) vectors passing these fixed rows. The independent lower tile forces all later equations with probability Q^(−(2m−j)), since every later row contains one fresh entry multiplied by c. Consequently

    E(Q^δ | U) = 1+(Q−1) Σ_j A_j Q^(−R_j).

The elementary four-case identity

    (Q−1)A_j Q^(−R_j)
      = Q^(−R_(j−1))−Q^(−R_j)+(Q−1)d_j Q^(−R_(j−1))

telescopes on the left half. Let S_- = Σ_(j≤m) X_j with X_j=d_j Q^(m−R_(j−1)), and S_+ = Σ_(j>m) Y_j with Y_j=A_j Q^(m−R_j). With h=m−R_m,

    D_m = S_-+S_+ + (1−Q^h)/(Q−1).                           (1)

The subtraction matters. A missing early rise can erase a large amount from one cut but restore it at later cuts; (1) keeps only true drops on the early side and true rises on the late side. Reversal and transpose exchange the two sums.

For the exact mean, average over both tiles. A kernel vector with at least two nonzero coordinates has probability Q^(−2m) of satisfying the independent row equations. A one-coordinate vector cannot pass the fixed diagonal. Therefore E(Q^δ)=2−[1+2m(Q−1)]Q^(−2m), giving the displayed mean.

## The critical variance

Put i=j−1<m, r=R_i, and h_i=i−r. Conditional on the prior cut ranks, the row span is uniform in the remaining 2m−i coordinates: invertible changes among these future coordinates preserve all previously exposed ranks. Hence the drop chance is (Q^r−1)/(Q^(2m−i)−1). It follows that the conditional mean of X_j is O_Q(Q^(i−m)), uniformly in the prior marked history of drops and rises (these histories are likewise unchanged by changes among still-future columns). Its unconditional second moment is

    E X_j² = [E Q^h_i − Q^(−i) E Q^(2h_i)]/[1−Q^(−(2m−i))].

Here E Q^h_i=1+(Q^i−1)Q^(−(2m−i)) by counting the left kernel of a uniform rectangle. All fixed moments E Q^(a h_i) are bounded uniformly for i≤m: group ordered a-tuples of left kernel vectors by their span dimension t; the count before imposing the matrix is O_(a,Q)(Q^(i t)), and their annihilation probability is Q^(−t(2m−i)). Thus the diagonal sum is m+O_Q(1). The same-half cross terms are O_Q(1), by conditioning the later X_j on its past and summing the geometric mean bounds. By reflection the right half has the same second moment.

For the cross terms use the actual middle matrix U_[1,m]×[m+1,2m]. Conditional on its rank, its row and column spans are independent uniform subspaces by separate invertible row and column operations. The left sum uses only its column span and the independent upper-left tile, while the right sum uses only its row span and the upper-right-internal tile on rows and columns >m. The two sums are therefore independent given h. Their conditional means are O_Q(Q^h): for j=m+l, after deletion and before adding the new row, let d be the column nullity of the intermediate block. Then E[Y_j | this block]=Q^(l−1)(Q^d−1). Each nonzero vector supported on the remaining m−l columns lies in the central kernel with probability (Q^h−1)/(Q^m−1); the intervening l−1 independent later rows multiply that chance by Q^(−(l−1)). Thus

    E[Y_(m+l) | h] = (Q^(m−l)−1)(Q^h−1)/(Q^m−1).

The sum over l is O_Q(Q^h). Since E Q^(2h) is bounded, the left/right cross terms and the cross terms with the final term in (1) are all O_Q(1). This proves the claimed variance.

## Limit and failure of its second moment

For any fixed H the marked chain on cuts m−H,…,m+H converges in distribution. To see this, start with the rectangular deficiency at cut m−H, whose limiting law follows from the rank formula (or by counting full-rank factorizations), and use the delete probability above and the independent append probability 1−Q^(r'−(2m−j)) after deletion to rank r'. The centered transitions have limits, and the initial deficiencies are tight by the rectangle moments. These windows define consistent limiting marked chains.

The contribution of drops to S_- farther than H from center has expectation O_Q(Q^(−H)), uniformly in m, and the same is true for right rises by reflection. This gives a limiting version of (1) and convergence in law and in mean, by truncation and bounded moments for any fixed central window. The limit of each left summand's second moment as m→∞ at fixed distance H is at least 1 (and tends to 1 as H→∞), by the exact second-moment formula and the uniform rectangle moments. The nonnegative left sum consequently has infinite second moment, by monotone convergence. Adding a nonnegative right sum and the central correction, which has finite second moment, cannot remove that divergence. Thus a typical histogram is exponentially close in the original kernel observable, but its first rescaled correction is not controlled in L². Rare outer drops retain exactly the extra information hidden by a typical-cut description.
