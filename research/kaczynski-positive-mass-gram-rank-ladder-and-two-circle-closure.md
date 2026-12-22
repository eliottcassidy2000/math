# Positive mixed mass Gram tomography: the rank ladder and a finite two-circle finish

2026-12-22. Extends the named-entry budget from [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797952699363659) and the sharp positive mixed scalar theta budget from [the subsequent response](https://app.slack.com/archives/C0CR5PHT4LR/p1797952747655209). The theorem below concerns real rank-d Gram matrices and freely tunable strictly positive weights, not reconstruction of arbitrary noncommuting unitary holonomy.

## The result

For m named real unit vectors x_i of rank at most d (2 <= d <= m), the exact adaptive oracle Q(w)=||sum_i w_i x_i||^2, w_i>0, determines their Gram matrix with at most

    min{ m(m-1)/2, (d-1)m-(d-1)(d-2)/2 }

scalar reads. The second formula beats the exact named-entry budget dm-d(d+1)/2 when m>2d-1. In rank two it is m, sharp for m>=3 by the compact phase quotient argument in the linked response. For m=2 it is one by the first formula. No genericity assumption about the vectors. Rank one requires only one generic mixed read (finite sign configurations).

The stated positive oracle permits arbitrary ratios, equivalently independent weights in intervals (0,c_i) with known c_i>0. Simultaneous scaling is harmless since Q is homogeneous. We do not assert this for other physical restrictions on weights.

## 1. The residual relations pay for subsequent projections

After r orthogonal directions have been recovered, their component in each x_i is known. Let y_i be the residual after subtracting those components; its length l_i is known and the remaining rank is <=d-r. Each earlier reference weight row w^(j) has zero residual resultant: sum_i w_i^(j)y_i=0. Put these rows in W. At every genuine projection the new weight row is independent of previous rows, because its residual resultant is nonzero. Thus W has rank r.

Pick r pivot columns P, with F their complement, such that W_P is invertible. Then y_P=-W_P^{-1} W_F y_F, vector-valued matrix notation. Hence the m-r free residual vectors determine all the others; the coefficient vector in a new resultant is beta=w_F-w_P W_P^{-1}W_F (transpose conventions suppressed). This is a surjective linear map of w to beta.

If all residual lengths vanish, stop. Otherwise select a strictly positive baseline w such that one known nonzero residual length dominates the others: w_i l_i>sum_(j!=i)w_j l_j. Such a baseline exists, and guarantees R=sum w_i y_i !=0 for every feasible residual configuration. A Q-read minus the squared *known* projected resultant gives ||R||². Perturb the weight of any free coordinate j by a small nonzero delta, staying in the allowed box. Subtracting the baseline and delta² l_j² gives 2 delta <R,y_j>. This is an exact finite difference, not a derivative limit.

Query m-r-1 free coordinates, leaving one whose effective coefficient beta_j is nonzero (there must be one). Obtain the last projection from sum_(j in F) beta_j<R,y_j>=||R||². The r eliminated coordinates follow by the known relations. Divide by ||R|| to obtain all components along the new unit direction. This stage costs m-r reads and adds one genuine independent relation. Do this for r=0,...,d-3, unless the residual already vanishes.

## 2. The terminal plane costs m-r, not m-r+1

Now the residual rank is at most two, with n=m-r free coordinates. If at most one free residual vector has nonzero length its Gram matrix is already uniquely determined. Otherwise select two free nonzero-length coordinates a,b. Choose a baseline in the nonempty open dominance region above, avoiding beta_a beta_b=0 and (beta_a l_a)^2=(beta_b l_b)^2. These exclusions are proper polynomial zero sets because beta is surjective. Read the baseline norm and perturb only the other n-2 free coordinates.

In the plane with R on the positive horizontal axis, each of these n-2 recovered projections and known lengths yields at most two choices for its vertical coordinate (zero is one choice). For every such choice the two unresolved residual vectors must close the known weighted sum. The two weighted vectors have known unequal radii |beta_a| l_a and |beta_b| l_b. Thus the intersection of the two circles gives at most two choices. If the required closing vector is zero, unequal radii exclude that branch outright. Even rank-one and zero projections are included. Every candidate determines the pivot residual vectors by W, and then the full original Gram matrix. Discard candidates violating known constraints; at most 2^(n-1) remain.

A final strictly positive mass read separates the surviving distinct Gram matrices simultaneously. Any two differ by a nonzero symmetric matrix, so their Q difference is a nonzero quadratic polynomial; finitely many proper real algebraic zero sets cannot cover the open positive weight domain. Choose a rational weight vector off the union (rational vectors dense). One can choose it by finite search with exact comparisons, no claim of polynomial bit complexity. Total n reads for this terminal stage, including the baseline and at most one final read.

Summing the stage costs gives sum_(r=0)^(d-2)(m-r)=(d-1)m-(d-1)(d-2)/2. The separate m(m-1)/2 upper bound uses known diagonal and generic positive weight rows spanning the off-diagonal quadratic monomials; these monomials are linearly independent on the positive cone. In rank one there are at most 2^(m-1) possible Gram matrices, similarly one generic read suffices.

## 3. Precision: the single final read need not be a 4th-power loss

For the orthogonal-anchor sign family x_0=e_1, x_j=sigma_j e_2, j=1,...,k, the earlier anchor cosines are all zero; the remaining Gram fiber has K=2^(k-1) distinct elements. Normalize sum_i w_i=1. Every Q in [0,1], so any single resolving read must have minimum pair separation <=1/(K-1) for K>1. Conversely choose w_0=1/10, w_1=3/5, and distribute 3/10 over j=2,...,k in binary ratios 1,2,...,2^(k-2). Modulo simultaneous reversal fix sigma_1=+1. Then the signed resultant along e_2 is between 3/10 and 9/10, and successive distinct values differ by 2*(3/10)/(K-1). Squaring preserves separation at least (3/5)*(3/5)/(K-1)=9/[25(K-1)]. The normalized positive mixed read has optimal order 2^(-k) separation, not 4^(-k), on this entire fiber. This does not remove exponentially growing precision requirements. With tiny residual lengths the constant must deteriorate; the result is for this explicit sign fiber.

## 4. Archive splice (actual mechanisms, not equal-number claims)

* [July quadratic phase tree](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/07-reflections/lrc14-quadratic-phase-tree-minimal-calibration-opus-20260725.md): one anchored magnitude suffices for connected complex twist trees; odd cycles remove the anchor. Here a physical positive resultant replaces an isolated complex twist, and the accumulated zero-resultant weight rows are the surviving rank register. These are distinct oracles.
* [S665 address-coordinate derivative repair](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/07-reflections/address-coordinate-derivative-repair-s665.md): the diagonal determinant-12 example needs its actual named derivative, not another scalar. The finite difference above prices each such derivative only modulo the already known residual relations; discarding W would charge m coordinates again at every level.
* [Pollock conductor bispectrum](https://github.com/eliottcassidy2000/math/blob/ac67aecd4a692923d0c37281e1e457fff95f47e7/05-knowledge/results/pollock_contact_bispectrum_and_dyadic_top_bit_20261210.md): third-order shell comparison reads signs lost from a second-order autocorrelation, but dyadic top sign remains a true translation symmetry. Here the last-plane sign list is divided by the actual common orthogonal symmetry, not by a scalar normalization, before one mixed polynomial distinguishes it.

Starting card: [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md), which bounds linear probe spans; the new construction applies pivots to *weight relations on residual vectors*, even though the original physical reads are quadratic.

Scope: finite exact real arithmetic; no claimed lower bound for d>=3 beyond dimension, no numerical robustness outside the explicit family, and no claim to solve Erdos #600 or global arithmetic geometry. The remaining high-rank gap is d-1 reads above the smooth rank-d Gram dimension (d-1)m-d(d-1)/2 when the second bound wins.
