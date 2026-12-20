# The critical residual law admits a summable exponential coupling

The [critical-gauge branch measure](https://github.com/eliottcassidy2000/math/blob/5955d3aeea9e622623728aa06d7f84a3eac18d11/research/euler-gilbreath-crt-critical-residual-beta-law.md) has a stronger comparison than convergence of each fixed window. Its entire log-residual tape can be coupled to independent rate-three exponentials with **finite total absolute error almost surely**. The remaining error in the doubly exponential mass clock has an explicit limiting law, with mean 1 and variance 1/7.

## Coupling

Write α=4/3, s_n for the remaining mass, and t_n=log(1/s_n). On the trimmed subtree let U_n=s_(n+1)/(C s_n^α). The cited estimate is
```
sup_u |Pr(U_n≤u | prefix)−u³| ≤ K(log t_n)²/t_n
```
on [0,1], with U_n≥1/(C t_n). Therefore X_n=−log U_n is supported in [0,log(Ct_n)] and its conditional CDF differs from the rate-three exponential CDF by at most the same bound (use left limits at atoms). At each node use one fresh uniform variable to sample both X_n from its conditional quantile and E_n from the rate-three exponential quantile. This constructs the same branch measure and an iid tape E_n.

For two nonnegative random variables sampled from one uniform quantile, the expected absolute difference is the integral of the absolute CDF difference: the two threshold events are nested for each threshold and integration gives the expected distance. Thus
```
E(|X_n−E_n| | prefix)
 ≤ K(log t_n)² log(C t_n)/t_n + (C t_n)^(-3)/3.
```
The second term integrates the reference exponential tail above the source cutoff. Put t_*=(log C)/(α−1). The recurrence t_(n+1)=α t_n−log C+X_n gives t_n≥t_*+α^n(t_0−t_*). Take t_0 sufficiently large as in the branch construction. The conditional error is then O((n+1)^3 α^(-n)) uniformly over prefixes, since (log t)^3/t decreases for large t. The errors have summable expectations, so Σ|X_n−E_n|<∞ almost surely. For example, by the iid central limit theorem the centered sum of the first N log residuals divided by √N converges to the normal law of variance 1/9.

## Error in the log-mass clock

Center by T_n=t_n−t_*. Then T_(n+1)=α T_n+X_n, and summable expected errors give a finite normalized limit
```
Λ = lim α^(-n) T_n = T_0 + Σ_(j≥0) α^(-j−1) X_j.
Z_n = α^n Λ − T_n = Σ_(j≥0) α^(-j−1) X_(n+j).
```
Replacing X by E in Z_n changes it by at most α^(-1) Σ_(j≥n)|X_j−E_j|, which tends to zero almost surely and in L1. Hence Z_n converges in law to Z=Σ_(j≥0) α^(-j−1) E_j. Its Laplace transform and cumulants are
```
E exp(−u Z) = ∏_(j≥1) (1+u/(3 α^j))^(-1),    u≥0,
κ_r(Z) = (r−1)! / [3^r(α^r−1)].
```
In particular κ_1=1 and κ_2=1/7. The iid-clock approximation also identifies every fixed lag window: its stationary process satisfies Z_n^*=α^(-1)(E_n+Z_(n+1)^*), with E_n independent of the future term. Its lag-h covariance is α^(-h)/7, and it is the limiting joint law of the corresponding actual clock windows. This uses the constructed trimmed measure, not normalized Hausdorff measure on the whole fiber, the optimizer roster, or a model for consecutive-prime gaps.
