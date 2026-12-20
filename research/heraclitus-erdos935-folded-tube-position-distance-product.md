# The folded tube separates spatial location from normalized distance

The [folded #935 cap model](https://github.com/eliottcassidy2000/math/blob/7db56f1ffb15b956675ff671ff12bdf1745367ce/research/heraclitus-erdos935-even-strip-exact-tube-oscillations.md) has a [spatial limit independent of phase](https://github.com/eliottcassidy2000/math/blob/1a566e4133f944a9b48e6f087719cf5fab3a12be/research/heraclitus-erdos935-folded-tube-spatial-measure.md) but an oscillating mass. The next distinction is between the position X of a uniformly sampled tube point and its **relative distance** D=dist(X,K)/ε. Their joint law approaches a product, but only one factor forgets the phase.

Use the old notation b,g,s, normalized tube profile P, u={log_b(g/(2ε))}, and the self-similar probability μ with return-cylinder weights c_i^s. Define a probability ρ_u on [0,1] by
```
ρ_u([0,t]) = t^(1−s) P({u+log_b(1/t)}) / P(u),      0<t≤1.
```
Then the joint law of (X,D) is within O(ε^min(1,θ)) of μ×ρ_u in 1-Wasserstein distance, with the sum metric, where θ=log_b(λ/β₁), λ=b^s and β<β₁<1 as in the [linear cancellation note](https://github.com/eliottcassidy2000/math/blob/93b052d492ddabe350585170418f1ae5c25ed089/research/heraclitus-erdos935-folded-tube-linear-cancellation.md); choose θ≠1. In particular the binary Fibonacci joint rate is Θ(ε). The distance marginal has error at most O(ε^θ) in total variation. Frequency phase persists in the distance factor but not in the spatial factor or their dependence.

## Distance and shell counts

V(r)=|K_r| gives exactly P(D≤t)=V(tε)/V(ε). The old volume expansion immediately gives the displayed limiting CDF, uniformly in t. For the sharper total variation, write n=floor(log_b(g/(2r))). Away from the countable gap boundaries the shell consists of two positions in each gap longer than 2r and the two outside positions. Thus
```
V'(r) = 2A λ^(n+1)/(λ−1) − 2Σ_(m>n) r_m,
```
where r_m=a_m−Aλ^m. This is the differentiated exact cancellation: the nominal constant from the endpoints has canceled. The leading term is comparable to r^(−s), and the relative error is O(r^θ). Differentiating the normalized CDF on each interval, the true distance density has relative error O(ε^θ) from the profile density, uniformly away from the endpoints of those intervals. Integrating gives the claimed marginal TV estimate.

## Conditional location on a shell

Conditionally on the actual distance r, the location is uniform over the finitely many shell positions just counted, for almost every r. For r small enough that the first-level tubes are disjoint, the piece on branch f_i(K) is its pushforward of the shell at radius r/c_i. Its weight is V'(r/c_i)/V'(r), since shell positions are counted without a length factor. Because log_b c_i is integral, both radii have the same fractional phase and this ratio is c_i^s+O(r^θ), uniformly in phase. The 1-Wasserstein distance E(r) of the spatial shell probability to μ is therefore bounded for small r by
```
E(r) ≤ O(r^θ)+Σ_i c_i^(s+1) E(r/c_i).
```
For θ<1, divide by r^θ and use Σ c_i^(s+1−θ)<1. For θ>1 divide by r: along any branch the remaining radii increase geometrically until a fixed cutoff, so the accumulated O(r^(θ−1)) errors stay bounded. This gives E(r)=O(r^min(1,θ)). Couple each conditional spatial shell law to μ and then couple the distance marginal to ρ_u. Since r≤ε the two estimates give the claimed joint bound. In the binary Fibonacci case θ>1 is available, and projecting to the spatial coordinate preserves the earlier Ω(ε) lower bound.

Finally ρ_u is not phase-independent. For t=b^(−√2), phase independence would make P({u+√2})/P(u) constant; integrating its logarithm would force that constant to be one. Continuity and irrational rotation would then make P constant, a contradiction. Thus the relative distance has no ordinary weak limit as ε→0, even though the ordinary location does. This concerns only the geometric model, not prime tuples or the pointwise Erdős question.
