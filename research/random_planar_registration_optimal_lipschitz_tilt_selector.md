# One bounded tent score selects a staircase tilt with optimal Lipschitz stability

[Hadamard's two-moment score](https://github.com/eliottcassidy2000/math/commit/132dc569f242d84975bb477eb4b72a23565e089c) selects any prescribed tilted rectangle without spending leading planar retention. A single bounded 1-Lipschitz score gives a uniform **quadratic** separation instead of the cubic endpoint guarantee. It is pointwise optimal among all 1-Lipschitz scores depending only on absolute displacement.

Write μ_t for the limiting uniform arc-length distribution on the tilted rectangle with corners (0,t),(1−t,1),(1,1−t),(t,0). Under μ_t, let D_t=|X−Y|. The two positive-slope sides have total mass 1−t and D_t=t. On the other two sides the signed displacement ranges uniformly over [−t,t], with total mass t. Thus exactly
```
D_t  ≍  min(U,t),   U uniform on [0,1].
```
The uniform clipping representation holds at the degenerate endpoints too. In particular its mean is t−t²/2, so the first absolute displacement alone identifies the parameter through t=1−sqrt(1−2 E D_t). Separate shore marginals still do not tell t.

## Optimal robust score for a target

For a target u, score a retained join by f_u(D)=−|D−u|, and optimize its mean subject to the leading retention floor. The limiting score at u exceeds that at t by exactly
```
|t−u| (1−(t+u)/2)  ≥  |t−u|²/2.
```
To see this, couple both laws by the same U. If t≥u then D_t≥D_u; where they differ, both are at least u and f_u declines at unit speed. If t≤u then they are both at most u and f_u rises at unit speed. Hence f_u(D_u)−f_u(D_t)=|D_t−D_u| pointwise. Integrating gives the stated difference of the clipped means. The inequality is sharp at the endpoint u=1.

For any other 1-Lipschitz f, the absolute score difference is at most E|D_t−D_u| under this coupling. Therefore the one tent function attains the largest possible signed separation from **every alternative t at once**, subject to this bounded-slope model. Equivalently this gap is exactly the Wasserstein-1 distance between the two displacement distributions: the coupling bounds it above and the difference of means bounds it below. No shape reconstruction from arbitrary functions of both coordinates is assumed in the optimality claim.

## Finite variational selection and sensitivity

Use [near-maximal rectangle attainability and stability](https://github.com/eliottcassidy2000/math/blob/6ca1b5d41d683ea79c419f899c56f96cbbc31f04/05-knowledge/results/random_two_path_registration_sharp_planar_retention.md) and the limiting [uniform boundary mass](https://github.com/eliottcassidy2000/abstract-structures/commit/7c2f4cb37d6754b6a45513ec30f055b97a5cee87). The tent is bounded and continuous, so the same finite weighted-sweep optimization and limiting argument as Hadamard apply: all maximizing near-optimal survivors approach parameter u, with no loss of leading retention. The point weights can be computed directly from ranks. This neither assumes a unique finite optimizer nor moves the vertices in a chosen planar embedding.

Quantitatively, if the empirical scores of a candidate and a target-shaped competitor each differ from their fitted limiting score by at most ε, and the candidate scores at least the competitor, then |t−u|≤2sqrt(ε). More generally score shortfall η adds under the bound sqrt(4ε+2η). The exponent 1/2 cannot be improved uniformly over targets using a 1-Lipschitz displacement read, since the maximum possible separation at u=1 is exactly (1−t)^2/2.
