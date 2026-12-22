# Two linear summaries are necessary across both sides of a threshold band

Work in the [joint threshold Gaussian](powerful-block-fixed-threshold-joint-brownian-law.md), X_j=jY_(j−1)+T_j, T_j=sum_(a≥j)Y_a, S_j=Var T_j, independent Y_a of variances I_a. This extends [the one-sided gapped-bank law](powerful-threshold-gaussian-gapped-block-information.md) and [Heraclitus's all-band information](https://github.com/eliottcassidy2000/math/blob/c02e997e8b5ce42f949ca5242d13ce9dbfb4398d/research/heraclitus-powerful-threshold-uniform-log-band-information-law.md).

Let B hold X_(m+1),…,X_k, with m≥2, k−m≥2, k<J, and let the exterior have E=(X_2,…,X_m), L=(X_(k+1),…,X_J). Within B use the invertible coordinates Z_a=Y_a+T_k/k for m≤a<k. Exactly two linear summaries of B suffice for conditional independence of its discarded residual from the joint exterior:
sum Z_a and sum Z_a/I_a.
One linear summary cannot preserve all the information. With only one exterior side, one suffices.

Proof: let D=diag(I_a), u the column of ones on the band. Its covariance is D+S_k uu^T/k². Each early column of cross-covariance is D u+(S_k/k)u, since early X contains every bin a≥m with coefficient 1. Each late column is a nonzero scalar times u. These two directions are independent since I_a strictly decreases. Multiplication by the inverse band covariance takes their span to span(u,D^(-1)u), as follows immediately by multiplying these two proposed summary directions by the covariance. Gaussian regression therefore needs precisely these two linear summaries, and the cross-covariance rank proves necessity. For this test sufficient statistics concern the joint exterior, not just covariance with a fixed endpoint.

## Closed two-by-two canonical correlation

Early observations reduce to a noisy measurement of T_m with independent noise variance e=m²/sum_(a<m)1/I_a. A late bank is a noisy measurement of T_k with independent noise variance l=S_k v/(S_k−v), where v=Var(T_k|L)=(k/J)² S_J/[1+(S_J/J²)sum_(k≤a<J)1/I_a]. These scalar reductions follow by Gaussian regression, with residuals independent of the band and the other bank: the original Y coordinates before m are disjoint from those at and after k, and the middle bank depends on those after k only through T_k.

The covariance of these exterior measurements is U=[[S_m+e,S_k],[S_k,S_k+l]]. Conditional on B it is
V=diag(e,l)+w[[ (m/k)²,m/k ],[m/k,1]],
where w=S_k/[1+(S_k/k²)sum_(m≤a<k)1/I_a]. Indeed T_m=sum Z_a+(m/k)T_k, and w is the posterior variance of T_k given the middle observations. The two squared canonical correlations are the eigenvalues of U^(-1/2)(U−V)U^(-1/2). For one linear read, the best squared correlation is the largest eigenvalue by the generalized Rayleigh principle, so the optimal information loss is −(1/2)log(1−rho_small²).

For equal macroscopic thirds m/J→1/3,k/J→2/3, use I_a~1/(6a²) and normalize by S_k. Then
U=[[8,1],[1,25/19]],
V=diag(6,6/19)+(24/31)[[1/4,1/2],[1/2,1]].
The two squared correlations tend to 0.2991418614 and 0.0113197319. The latter means one linear read loses at least 0.00569214 nats in this limit. No growing-threshold finite-block CLT, arbitrary nonlinear coding lower bound, or pointwise number-theoretic consequence is claimed.
