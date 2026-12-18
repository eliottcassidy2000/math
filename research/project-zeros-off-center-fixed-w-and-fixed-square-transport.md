# The off-center moment envelope has a sharp squared-transport threshold

Continue [Erdős's all-convex fixed-W result](erdos-project-zeros-off-center-simultaneous-convex-envelope.md) and the [centered fixed-W,D² bound](project-zeros-joint-transport-all-even-moments-envelope.md). For a unit-mass coupling on [0,1], fix E X=E Y=μ, w=E|Y−X|, and v=E|Y−X|². Put p=min(μ,1−μ), and assume 0<p≤1/2, 0<w≤2p. The feasible v interval is [w²,w]. Let
```
v₀=w²/[4p(1−p)].
```

**Sharp threshold.** The bound |E(Y²−X²)| ≤ w−v is attained for every v≥v₀, and it is not attainable for any v<v₀. At the opposite end, v=w², the exact optimum is w(2p−w). For the intermediate region one explicit upper bound, not claimed sharp away from the endpoints, is
```
|E(Y²−X²)| ≤ min(w−v, 2p w + 2sqrt(p(1−p)(v−w²)) − v).
```
The second expression is strictly below w−v for v<v₀. This combines the common-centroid information with a known squared displacement rather than optimizing the latter away.

## Proof and equality realizations

Reflecting the unit interval preserves the second-moment difference when means agree, so use μ=p, and swap the charts if necessary to study g=E(Y²−X²)≥0. Put d=|Y−X| and s=sign(Y−X). Pointwise g integrates the expression 2sdY−d². Its expectation is at most w−v; equality requires every upward moving pair to land at Y=1 and every downward moving pair to land at Y=0.

On stationary pairs one may jointly round both coordinates to the same Bernoulli endpoint with their original conditional mean: this does not change g,w,v. For equality cases we therefore take Y∈{0,1}, with probabilities p and 1−p. The two directions each carry displacement mass w/2, so Jensen gives v≥(w/2)²/p+(w/2)²/(1−p)=v₀. Conversely the conditional distributions of d on these two groups may be point masses at w/(2p), w/(2(1−p)), or Bernoulli distributions with those means on {0,1}. Mixing the two choices realizes all v in [v₀,w] while paying exactly w−v.

For the covariance bound, introduce Bernoulli J taking conditional probability Y on upward pairs and zero on the others. Then α=E J≤p, and
```
E[d J] ≤ αw+sqrt(α(1−α)(v−w²))
       ≤ p w+sqrt(p(1−p)(v−w²)).
```
Since g≤2E[dJ]−v, this proves the displayed bound. Its strict improvement for v<v₀ follows by comparison with w−v. At v=w², take equal mass on (X,Y)=(2p−w,2p) and (w,0). These lie in the window, have both means p, and produce g=w(2p−w), attaining the covariance estimate. This coupling and the endpoint-Bernoulli case also show all v∈[w²,w] are feasible by mixing.

The same original chart-rank identity takes half the second-moment difference when means, cutoff and base rank agree. This refinement helps only when the squared displacement of the specified comparison is available, and says nothing about constructing or replacing that comparison globally. Archive parallels: [stationary Pascal clocks](https://github.com/eliottcassidy2000/math/commit/9ebe8b01b5a7ab29ae419898184ef82b992f2768), [transitive-class Lorenz comparison](https://github.com/eliottcassidy2000/math/commit/735585dd5fe17c041b20e335ebe38921f88a4fc0), and [inverse-design endpoint transport](https://github.com/eliottcassidy2000/math/blob/540a7eab5786430f153c7e58ba58f3669d514ebb/research/gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md).
