# A sharp staircase window and a smooth read have finite mixed covariance

Combine the [closed macroscopic endpoint variance](https://github.com/eliottcassidy2000/math/blob/1b768e48f487ba1c0222849d6a95f9f65177edfc/research/euler-staircase-macroscopic-variance-closed-endpoint-form.md) and the [reflected log energy](https://github.com/eliottcassidy2000/math/blob/d8e26c931ecb94fbc6eda5a0c47294eba17b251f/research/gilbreath-staircase-smooth-field-reflected-log-energy.md). At the fair binomial clock, take bulk endpoints 0<a<b<1, a smooth test f compactly supported inside (0,1), and the window count N_(a,b]. Write z(x)=sqrt(1−x²) and R(x,y)=log((z(x)+z(y))/|z(x)−z(y)|). Then
```
lim Cov(N_(a,b], S_m(f))
  = 1/(2π²) ∫ f′(y) [R(a,y)−R(b,y)] dy .
```
In particular the count normalized by its √log m scale is asymptotically uncorrelated with each fixed smooth read. This does not prove independence or a smooth CLT.

Anchor the cumulative centered count C_m(x) at a bulk point below the windows and the test support. The centered window is C_m(b)−C_m(a); summation by parts gives S_m(f)=−∫f′(y)C_m(y)dy. Polarize using V_m(x,y), the variance of the interval between x and y. The anchored terms either cancel when subtracting the two counts, or are constant in y and disappear against f′. Thus the covariance is exactly half the integral of f′(y)[V_m(b,y)−V_m(a,y)]. The log m terms cancel, and the single-endpoint terms of the limiting variance either cancel or integrate to zero. Its remaining two-endpoint term is −R(x,y)/π², giving the formula. Dominated convergence follows from the same bulk bound as the smooth-smooth formula: C+|log|a−y||+|log|b−y|| is integrable.

A useful check is f supported to the right of b. There the log kernel is smooth and an integration by parts gives a strictly negative limit whenever f is nonnegative and nonzero. In fact it is exactly
`−1/(2π²) ∫_a^b ∫ f(y) Hbar(x,y)/(y−x)² dy dx`,
where Hbar is the positive symmetrized factor in the [bulk variance calculation](https://github.com/eliottcassidy2000/math/blob/9cb5f6e994e33a7eaa5e9ed34f3d1327c8e778bf/research/gilbreath-staircase-sine-variance-macroscopic-correction.md). This also agrees with the fact that disjoint determinantal reads with nonnegative weights have nonpositive covariance. The mixed formula allows the smooth support to cross either named endpoint without using a divergent point variance. Abstract geodesic statistics only.