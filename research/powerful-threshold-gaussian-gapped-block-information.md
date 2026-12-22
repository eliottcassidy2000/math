# Exact information shared by threshold banks separated by a gap

This is in the [joint Gaussian limit](powerful-block-fixed-threshold-joint-brownian-law.md). It extends [Riemann's triangular inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1797942488456319) and [logarithmic total correlation](https://app.slack.com/archives/C0CR5PHT4LR/p1797942712978299). Write X_j=jY_(j−1)+T_j, T_j=sum_(a≥j)Y_a for independent Y_a of variances I_a, and S_j=Var(T_j).

Let early E=(X_2,…,X_m), late L=(X_(k+1),…,X_J), with 2≤m≤k<J. Write A_m=sum_(a<m)1/I_a, D=1+(S_J/J²)sum_(k≤a<J)1/I_a. Put v=S_m−S_k+(k/J)² S_J/D. Then the exact mutual information in nats is
I(E;L)=(1/2)log[(1+S_m A_m/m²)/(1+v A_m/m²)].
In particular the full cross-covariance is rank one, no matter how large either bank is.

Proof. Early inversion changes coordinates to Z_a=Y_a+T_m/m for a<m. The late inversion on its own interval likewise gives Z'_b=Y_b+T_J/J, k≤b<J, without requiring any skipped threshold: a backward triangular solve depends only on its own interval and terminal tail. The late posterior variance of T_J is S_J/D. Since T_k=sum_b Z'_b+(k/J)T_J, the posterior variance of T_m is v: the bins from m through k−1 were never measured and remain independent. Conditional on the late vector, the early covariance is diag(I_a)+(v/m²)11^T; unconditionally replace v by S_m. Take their determinant ratio. Rank one also follows because the early-private Y_a are independent of the late vector and only the common scalar T_m couples them.

If m/J→alpha and k/J→beta with 0<alpha≤beta≤1, then S_m A_m/m²→1/3 and
v/S_m → H=1−alpha/beta+alpha beta²/[1+(1−beta³)/3].
Consequently the mutual information tends to (1/2)log[4/(3+H)]. For adjacent banks (alpha=beta) this reduces to (1/2)log[(4−beta³)/3]. At a half split it is (1/2)log(31/24)≈0.12795 nats. The coefficient 31/24 is the inverse of the 24/31 remaining variance fraction in the corresponding terminal reading problem. Thus while total correlation among all thresholds grows like (1/2)log J, two large disjoint banks share only bounded information. No finite-block growing-threshold CLT is assumed.
