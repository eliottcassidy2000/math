# Near-source Gaussian stars: the current profile of the last return spokes

2026-12-11. Expands [Euler's fixed-return-star probability](https://app.slack.com/archives/C0CR5PHT4LR/p1797000220641019) from a scalar into a conditional joint law. Fix L≥1. At a vertex of the Gaussian circulation tournament take M=n−1 incident currents oriented outward in their sign convention. Condition that k=M−L specified spokes point outward (positive). Use the unnormalized star realization as M independent standard normals conditioned to sum to zero. Multiplying all coordinates by any common covariance-normalizing factor 1+O(1/M) gives the same limits.

Let X_i, i≤k, be the positive outward currents, S their sum, and Y_1,...,Y_L the unrestricted return coordinates. Then:

* S−sqrt(Lk) converges to N(0,L/2).
* The empirical distribution of sqrt(k/L) X_i tends in probability to Exp(1). Also sqrt(k/L) max_i X_i−log k tends to the standard Gumbel, independently of the S fluctuation and of the return-coordinate residuals given S.
* The vector (Y_j+sqrt(k/L))_(j≤L) converges to a centered multivariate normal of covariance I_L−(1/(2L))11^T. In particular all L unrestricted spokes point inward with probability tending to one. Prescribing the sign of any fixed subset of these return spokes does not change the leading near-source probability multiplier.

## Exact factorization and transfer in total variation

The incident block has covariance I−11^T/M, so its law is the stated conditional Gaussian. Given the positive current vector of sum S=s, the remaining coordinates are
```
Y_j=−s/L+G_j−bar G,
```
where G_j are independent standard normals and the centered residual is independent of all outward coordinates. The outward density over the positive orthant is proportional to exp(−sum X_i²/2−S²/(2L)). Make the exact change X_i=S U_i, with U uniform on the k-simplex. Before the additional internal weight exp(−S² sum U_i²/2), independent baselines are S²/L distributed as χ²_k and U uniform simplex. Their internal weight converges in probability to exp(−L), since S²/(Lk)→1 and k sum U_i²→2. It lies in [0,1], so it also converges in L¹; normalizing the density gives total-variation distance tending to zero from the independent baseline for (S,U). The same is true including the independent return residuals. This supplies a joint limit, not merely a saddle calculation for the probability.

Under the baseline, the delta method on χ²_k gives S−sqrt(Lk)→N(0,L/2). Represent U_i=E_i/sum E_j with E_i iid Exp(1). The empirical exponential law follows by the law of large numbers and the normalization tending to one. The maximum exponential has Gumbel limit after subtracting log k, and replacing its scale by the normalized scale introduces O_P(log k/sqrt k)=o_P(1). By the baseline independence this extreme is independent of the S fluctuation and the centered return residuals. Substitution in the Y formula gives covariance (I−11^T/L)+11^T/(2L)=I−11^T/(2L). The negative centers diverge, yielding the sign claim.

In this conditioning, a tiny positive average signal on order k outward coordinates is accompanied by only L opposing coordinates of order sqrt k. The two scales, the extreme positive fluctuation, and return correlations all come from the same sum constraint.
