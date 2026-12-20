# Every homogeneous phase is exact from count seven onward

[Euler's higher-lane no-reversal theorem](https://github.com/eliottcassidy2000/math/blob/87e531d1f25114fe3afabce7c1d21748825e41b9/research/euler-gilbreath-m-lane-no-reversal.md) leaves the first onset at each count as a separate comparison. The [diverging-total rounding proof](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) is eventually exact but does not give a threshold. An explicit tangent-loss comparison settles all counts m≥7.

With c the inflection, s=z* the tangent point, and M=Δ(s)/s, take a bank with at least m available lanes and
```
m≥7,       (m−1)s ≤ D ≤ ms.
```
Then the exact optimal total gain is
```
max{(m−1) Δ(D/(m−1)), m Δ(D/m)}.
```
The two homogeneous banks are the only optimizers up to permutations, and both occur only at their single crossing. Thus this gives exact critical deficits for every m≥7 via the scalar adjacent equality, and reduces the unsolved finite onset comparisons to a finite set of smaller counts.

## Exclude all exceptional lanes by an explicit loss budget

Write g(z)=Mz−Δ(z). The following loose bounds suffice:
```
.788 < s < .789,      .5165 < c < .5166,      M > .75,
Δ(.05) < .0062,      Δ(.5166) < .351,
q(.05) < .235,       q(.921) > .43,          Δ''(.855) > −2.4,
```
where q=Δ'. They follow from the explicit formulas in the [continuum proof](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md) and [monotone curvature](https://github.com/eliottcassidy2000/math/blob/4ecf5c7f98956aa7914e79f8156341382a7895a3/research/euler-gilbreath-coexistence-transversality.md). For reproducibility, the log/atanh intervals may use the [integer routine in the unit-deficit certificate](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md). To bracket s, the sign of zq(z)−Δ(z) is positive at .788 and negative at .789. The value Δ(.789)/.789>.75 gives the M bound. To bound c use the sign of Δ'' at .5165 and .5166, as in the adjacent switch certificate.

Take k nearest to D/s, thus k∈{m−1,m}. The associated positive lane value D/k satisfies |D/k−s|≤s/(2k), hence it lies above c and below .855. By monotone curvature, |Δ''|≤2.4 on that interval. Its total tangent loss is
```
k g(D/k) ≤ (2.4 s²)/(8k) < .03113,
```
using k≥6. Every optimizing bank therefore has total tangent loss below .03113. On [.05,c], g is concave, so its minimum is at an endpoint. At .05 the loss exceeds .75·.05−.0062=.0313; at c it exceeds .75·.5165−.351=.036375. Therefore an exceptional lane must lie strictly below .05.

By [the active-count cap](https://github.com/eliottcassidy2000/math/blob/e5d08f67a73920f0d407077e8c5d3439c4e9a8/research/gilbreath-two-lane-global-regime-through-tangent.md) any optimizer has at most m positive lanes. The best bank with at most m−1 lanes is already known to be homogeneous with exactly m−1 lanes by Euler's endpoint comparison (feasible since D≤ms<m−1 for m≥7). If an optimizer instead has m active lanes and an exception x<.05, its other m−1 lanes have common deficit y∈[c,ms/(m−1)]⊂[c,.921]. Their marginal is q(y)>.43 while q(x)<.235. Moving a little deficit from x to one large lane strictly improves the gain, a contradiction. Thus only the two equal-active banks remain. Their scalar comparison is the unique adjacent-count crossing from the exact rounding proof: Δ(z)/z decreases as the smaller count moves above s and increases as the larger approaches s from below.

A named comparison here avoids an asymptotic safety factor. The [exceptional lane near one](https://github.com/eliottcassidy2000/math/blob/78772f00fdaba47b0b48358fd169be968e58513e/research/gilbreath-finite-deficit-exceptional-lane.md) shows why small totals genuinely differ. The [finite switch certificate](https://github.com/eliottcassidy2000/math/blob/aabfd62afe98a1e9c994a985cf5cd0122dfacb09/research/gilbreath-first-homogeneous-switch-certified-bracket.md) illustrates the interval tools for the remaining small counts. In the [marked local height comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), likewise a global cost cap excludes individual defects before the surviving homogeneous arithmetic can be compared. This is Gaussian coefficient optimization only.
