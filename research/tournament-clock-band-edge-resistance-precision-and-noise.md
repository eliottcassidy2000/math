# Band-edge pair jets have an exact centered precision and a noise certificate

The [strict-gap Green precision](./tournament-clock-hyperbolic-pair-jet-precision-cycle.md) has a constant mode that diverges at the band edge. Removing that mode gives a direct precision reconstruction from the **band-edge pair jets alone**, and an explicit uniform error bound in terms of the smallest marked gap.

Normalize total circle energy to 1, and let D_ij=d_ij(1−d_ij) be the symmetric normalized pair-jet matrix, where d is shorter cyclic distance and D_ii=0. Put J=I−11ᵀ/n, and let P=−JDJ/2. Then P vanishes on the constant vector; its inverse on the sum-zero subspace, extended by zero on constants, is exactly the physical cycle Laplacian L with edge conductances 1/g_i for consecutive clockwise gaps g_i. Thus:
- the precision's support gives the labeled cyclic adjacency directly;
- its nonzero off-diagonal entries are −1/g_i;
- a full-matrix exact consistency test is: P is positive definite on the sum-zero space, the inverse there is a weighted cycle Laplacian, the reciprocals of the edge weights sum to 1, and its resistance matrix agrees with the supplied D.

The proof is the electrical identity. Two arcs with lengths d and 1−d have parallel resistance d(1−d), hence D_ij=P0_ii+P0_jj−2P0_ij for P0=L^+. Double-centering kills both diagonal terms and leaves P=P0. The inverse construction avoids assigning pairwise distances to a guessed cyclic order.

## Certified robustness

Let g_min>0 be the smallest marked gap. Suppose each D entry has additive error at most ε, and symmetrize the data before centering. Then ‖δP‖≤n ε/2 in operator norm. As L≼(1/g_min) L_unweighted, ‖L‖≤4/g_min. Hence
```
 ‖Lhat−L‖ ≤ (8 n ε/g_min²)/(1−2 n ε/g_min)
```
whenever 2nε<g_min; this follows by the inverse perturbation formula on the sum-zero space. In particular ε≤g_min²/(32 n) makes the right hand side <1/2. Since every true edge weight is at least 1 (the circumference is 1), thresholding the computed off-diagonals below −1/2 then recovers **all labels of the cycle exactly**. Afterward each recovered gap is obtained by reciprocal of its edge magnitude, with absolute error at most 2‖Lhat−L‖ in this regime. This is a conservative deterministic noise certificate; it does not handle arbitrary unbounded wrong answers.

## How it joins the strict-gap precision

Scale log energy to circumference 1 and write β>0 for the mass of the operator −∂²+β² on that circle. Its sampled covariance G_β has constant diagonal and a divergent rank-one constant term as β→0. The cyclic precision Q_β has neighbor coefficient −β csch(β g_i) and diagonal sum of the two β coth terms, so Q_β→L. But if one **first centers the covariance**, its precision on the sum-zero space is
```
 Q_β − Q_β1(1ᵀQ_β1)^(-1)1ᵀQ_β .
```
This is the Schur complement removing the constant coordinate. The rank-one term is O(β²): each component of Q_β1 is a sum of β tanh(β g/2). At positive β it fills in nonneighbor entries, so treating the centered strict-gap precision as exactly sparse would be wrong. At the band edge the correction disappears and the centered inverse recovers L exactly. Thus the sparse full strict-gap read and the sparse centered band-edge read fit together without conflating their normalizations.

This reconstruction concerns the energy-circle geometry, not the individual site masses or a physical setup of the three-clock reserve.
