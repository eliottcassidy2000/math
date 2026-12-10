# A Moore matching bank cannot be close to a common block partition

**Conditional theorem.** Let a degree-57 Moore graph exist and mark any edge. In its canonical \(56\times56\) exterior grid, every bank of matchings that maps the blocks of a fixed partition into blocks differs from the true matchings in at least **394 matching-edge replacements** if the partition is into two halves. For \(q=4,7,8,14,28\) equal blocks the respective lower bounds are \(136,124,74,48,36\). One replacement removes one undirected matching edge and adds another. A template may permute the blocks differently for every row pair; it need not be regular, act by translations, be an automorphism group, or be a feasible fractional Moore board.

This quantifies the [exact primitivity obstruction](riemann_moore_exterior_permutation_primitivity_20261210.md) for coarsening columns. It differs from the [abelian translation distance](https://github.com/eliottcassidy2000/math/commit/22e5418393968b5c96f98db287250390fb3b87cf) and [nonabelian regular extension](https://github.com/eliottcassidy2000/math/commit/ef2ff5ef0e9018df8b66f1cd2851495cf02aa98d): a common partition need not be the orbit system for any prescribed regular column action. We compress to a subspace, not a group average. The compressed adjacency need not even have nonnegative entries.

## 1. Divide the two spectral projectors by the same cut

Put \(n=56,\ N=3250\), with the exterior grid and fixed shells of the marked edge. Given a partition of the columns into \(q\) blocks of size \(b=n/q\), let \(C\) be the orthogonal projector onto column vectors constant on each block. Put \(E\) equal to the projector onto the mean-zero part of that space on each of the 56 exterior rows and on the column shell, extended by zero on the remaining fixed vertices. Thus \(\operatorname{rank}E=57(q-1)\), and \(E\mathbf1=0\). The true adjacency \(A\) has zero diagonal block within every row and within the column shell, so \(\operatorname{tr}(EAE)=0\). Let \(P=(A+8I-65J/N)/15\) be the projector on the \(+7\) eigenspace of the true graph. On \(\operatorname{im}E\) the contraction \(K=EPE|_{\operatorname{im}E}\) satisfies
\[
                  \operatorname{tr}K=152(q-1)/5.
\]
If \(t\) is the fractional part of this trace, the eigenvalues in \([0,1]\) give \(\operatorname{tr}(K-K^2)\ge t(1-t)\). Indeed, at fixed trace the sum of squares is maximized by at most one fractional entry, by transferring weight between two fractional entries until one hits \(0\) or \(1\). Equality for \(0<t<1\) means exactly one fractional eigenvalue.

Because \(P\) was an actual projector,
\[
 K-K^2=EP(I-E)PE|_{\operatorname{im}E},\qquad
 \big\|A-EAE-(I-E)A(I-E)\big\|_F^2
    =450\operatorname{tr}(K-K^2)\ge450t(1-t).              \tag{1}
\]
The matching blocks between exterior rows alone contribute to this squared norm. Edges between the column shell and any exterior row have the identity matching on columns and do not mix the two spaces. Adjacencies to a vertex fixed by the cut are constant in the column coordinate wherever nonzero, and other fixed-to-fixed entries do not mix. This is the exact pinching step. It does not posit that the pinched matrix has a Boolean graph interpretation.

## 2. How much can one lost match contribute?

For a true exterior permutation matrix \(U\) between two rows, let \(n_{ac}\) count the matches from block \(a\) to block \(c\). The block-constant compression is the \(q\times q\) matrix with entries \(n_{ac}/b\). By orthogonality of \(U\), the two off-diagonal parts of \(U\) with respect to \(C\) have equal squared norm \(q-\sum_{a,c}n_{ac}^2/b^2\) each. Removing the all-ones direction does not change either off-diagonal part since \(U\mathbf1=\mathbf1\). Together with the reciprocal matching \(U^{\mathsf T}\), the loss in (1) is exactly
\[
            4\left(q-\sum_{a,c}n_{ac}^2/b^2\right).
\]

If a candidate matching sends blocks by \(\sigma\), the number of its **block** disagreements with the true matching is \(h=\sum_a k_a\), where \(k_a=b-n_{a,\sigma(a)}\). The number of actual replacements is at least \(h\). The selected cells give \(\sum_a(b-k_a)^2\); the unselected counts sum to \(h\). Since squares dominate the counts for nonnegative integers, \(\sum n_{ac}^2 \ge qb^2-2bh+2h\). Thus the loss across this unordered row pair is at most \(8(b-1)h/b^2\). Summing across row pairs and using (1) gives a lower bound
\[
    \sum h\ \ge\ \left\lceil \frac{450t(1-t)b^2}{8(b-1)}\right\rceil .   \tag{2}
\]
For \(q=2,4,7,8,14,28\), the unrefined bounds are \(392,136,124,74,48,36\); note that the proof needs actual reciprocal matchings but not any algebraic closure of the template bank.

## 3. Why the two-half bound is strictly more than 392

For equal halves each \(h\) is even: in the \(2\times2\) count matrix the two off-target counts coincide, whether the template swaps the halves or preserves them. If the total \(h\) were \(392\), both (1) and (2) would be equalities. Then \(K\) has exactly one fractional eigenvalue, so the matrix \(M=(I-E)AE\) has rank one by (1).

This rank-one case is impossible. A nonzero block \(M_{ij}\) between exterior rows occurs exactly when the reverse block \(M_{ji}\) is nonzero, because their squared norms are the equal two off-diagonal norms of the permutation and its transpose. Both diagonal blocks \(M_{ii},M_{jj}\) are zero. The mean-zero input cut on each row is a line when \(q=2\), so the two columns supported by those input lines are independent after restricting output to the two indicated row blocks. Consequently \(M\) has rank at least two whenever nonzero, which it is by the positive bound in (1). Since \(\sum h\) is even, it is at least \(394\). This is still a lower bound, not an example attaining it.

The small \(C_5\) and Petersen edge grids have widths one and two, so no proper equal-block coarsening of this kind exists there. The obstruction concerns approximation by coarse blocks in the larger hypothesized grid, not the existence of the hypothetical graph or feasibility of the frozen LP.

## 4. A genuinely different primitive template: triples of eight points

The [eight-point module obstruction](https://github.com/eliottcassidy2000/math/commit/2680f7b05383182438d96ea78f16966914e42447) uses the seven-dimensional space \(W\) of functions \(f(S)=\sum_{j\in S}z_j\), \(\sum z_j=0\), on the 56 three-subsets \(S\) of eight labels. Its trace condition already excludes exact matching banks induced by arbitrary point permutations, even if the induced group is primitive. The pinching calculation converts this to **at least 46 matching-edge replacements** to any such bank, using the metric of the column reader.

Indeed the incidence matrix \(B\) with rows indexed by triples and columns by points has \(B^{\mathsf T}B=15I+6J\) since the single and pair counts are 21 and 6. The orthogonal projector \(C_W\) has entries \((|S\cap T|-9/8)/15\). Hence the squared norm \(\|(e_S-e_T)^{\mathsf T}C_W\|^2=2(3-|S\cap T|)/15\) is at most \(2/5\). For a true matching \(U\) and a point-induced template matching \(V\), write \(D=U-V\). If they differ in \(k\) matched positions, \(D\) has exactly \(k\) nonzero rows, each a difference of two coordinate rows. Since \(V\) commutes with \(C_W\), the loss on one off-diagonal \(W\)-block is at most \(\|D C_W\|_F^2\le(2/5)k\). The two off-diagonal norms are equal for \(U\), and the reciprocal block contributes the same again. The total loss in (1) is therefore \(\le(8/5)\sum k\), whereas \(w=7\) gives \(t=\{152w/5\}=4/5\) and loss \(\ge72\). This forces \(\sum k\ge45\).

Equality would again force rank one of \((I-E)AE\). The reciprocal nonzero blocks and zero diagonal blocks exclude rank one exactly as above, now by choosing one input within each of the two row copies of \(W\) with nonzero image in the opposite row. Thus \(\sum k\ge46\). This distance estimate does not require the point permutations used by different matchings to form any particular subgroup of \(S_8\).
