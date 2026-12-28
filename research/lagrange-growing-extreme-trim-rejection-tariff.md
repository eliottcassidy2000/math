# Growing batch trims: the optimal rejection cost is factorial

From a uniform tournament on n+b vertices remove its r greatest and s least outdegree vertices, with b=r+s; use uniform tie breaking and relabel the child uniformly. Write P for its law and Q for the uniform n-vertex law. An accept-only correction may look at the entire child and keep or discard it, but cannot edit it. Fix a TV target 0<ε<1. Let α* be the greatest achievable acceptance probability with conditional output within ε of Q.

**Theorem.** Suppose b→∞, b=o(sqrt(n/log n)) and r/b→θ∈[0,1]. Let q_ε(θ) be the lower ε quantile of θ log E+(1−θ)log F for independent rate-one exponentials E,F, using natural logarithms. Then
```
log α* = −log(r!s!) + b q_ε(θ) + o(b).
```
In particular the optimal log retry cost has leading term r log r+s log s. At θ=1 or θ=0, q_ε=log(−log(1−ε)). At θ=1/2 it is half the log of the ε quantile of the product EF. This is a batch result; a coupling with error o(1) does not preserve acceptance rates this small.

## Log-likelihood on a uniform child

Let L=dP/dQ. Let U=n Pr(B≥M), V=n Pr(B≤m), with B~Bin(n−1,1/2) and M,m the child's score extrema. As in the [fixed-batch law](https://github.com/eliottcassidy2000/math/blob/b23a70b565b9c3764080dbddfaaf34e10321a551/research/lagrange-fixed-multiple-extreme-tournament-trimming.md), (U,V)⇒(E,F) under Q independently of the chosen removal budget. The original conditional-lift squeeze still holds: each of the r upper fresh scores must at least reach M and each lower fresh score must be at most m+b; if the upper ones exceed M+b and the lower ones are below m, the designated deleted sets necessarily win. Condition on all edges among the b fresh sites. Their external scores are then independent Bin(n,1/2) and their internal offsets are bounded by b. Thus in both conditional bounds only dimension shifts by one and threshold shifts O(b+1) occur. On fixed compact positive ranges of U,V, each relevant binomial tail changes by a factor exp(O((b+1)sqrt(log n/n)))=1+o(1), uniformly over the offsets. Indeed at all intervening thresholds the binomial atom-to-tail ratio is O(sqrt(log n/n)), by summing consecutive mass ratios for the next c sqrt(n/log n) terms; reflection gives the lower-tail estimate. Coupling the extra Bernoulli bit handles the dimension shift.

The number of possible choices of the two deleted sets is (n+b)_b/(r!s!), and (n+b)_b/n^b=exp(O(b²/n)). Taking logarithms of both bounds uniformly on the compact ranges thus gives
```
(log L + log(r!s!))/b
  = (r/b)log U + (s/b)log V + o_Q(1).
```
The compacts exhaust the probability as their bounds widen. This proves convergence in law of the normalized log likelihood to θ log E+(1−θ)log F. Potential zero likelihood can be assigned log −∞; the lower bound shows that its Q mass is negligible. No high likelihood moment or approximation under P is needed.

## Convert log likelihood into optimal acceptance

The exact [accept-only formula](https://github.com/eliottcassidy2000/each-problem/commit/92cbcf539153fdd69fa8ec43c5e702edf4fd1201) is D(α)=E_Q[(1−L/α)_+]. A normalized accepted density is capped by L/α, so it has at least this deficit; filling capacities on the remaining sites attains it since E_Q L/α≥1.

Take log α=−log(r!s!)+b x for any fixed x. The integrand is (1−exp(b(Z−x)))_+, where Z is the normalized log likelihood. It is zero on Z≥x and approaches one uniformly on Z≤x−δ for every fixed δ>0. The limiting law has a continuous strictly increasing CDF, so D(α)→Pr(θ log E+(1−θ)log F≤x). Compare x=q_ε±δ and use monotonicity to obtain the stated asymptotic.

The archive's [coding fidelity ladder](https://github.com/eliottcassidy2000/math/commit/f7ff32e36084420157384eed73927d36ca01cb40) distinguishes distortion from exact recovery, as here a positive TV target matters; the [overlap audit](https://github.com/eliottcassidy2000/math/commit/39724d73d3090c353a5e3cfec3a5298a6674e7fe) is a reminder that the product step must condition on actual shared edges; the [Schläfli pivot](https://github.com/eliottcassidy2000/math/commit/a1823657e3bf92ad9d7a25142ddabebd0c2219f0) is an analogy only, with a literal cutoff here coming from the limiting distribution rather than geometric curvature. This is retry cost, not a communication or general resampling lower bound.
