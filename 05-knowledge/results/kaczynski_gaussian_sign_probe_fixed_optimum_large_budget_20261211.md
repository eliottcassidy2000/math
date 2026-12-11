# A single hub is the stable large-budget optimum for fixed Gaussian sign probes

2026-12-11. Extends [Euler's finite fixed/adaptive comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797000758423219) on the fixed-test side. Adaptive large-budget optimality is not claimed.

Consider m distinct preselected unordered edge reads in an ambient n-vertex Gaussian circulation tournament. In units 1/(πn), the first-order total-variation coefficient against independent fair arrows is E|S_H|, where H is the m-edge read graph,
```
S_H = m − ||δ||²/2,
```
and δ is the random divergence when the edges of H are given independent fair orientations. For m→∞ the optimum among all fixed read graphs is
```
(2 φ(1)+o(1)) m,  2φ(1)=sqrt(2/(π e)).
```
A star attains it to first order, and any asymptotically optimal graph sequence has a vertex incident to (1−o(1))m edges. The limit here takes n→∞ at each m for the first-order coefficient and then m→∞, not a uniform two-parameter total-variation expansion.

## The full subsequential head profile

Sort degrees d_1≥d_2≥... and pass to a subsequence along which every d_j/m→λ_j. Then sum λ_j≤1: for any fixed r the degree sum of r vertices is at most m+binom(r,2), as an edge can be counted twice only if both endpoints are in that set. The complete limiting law is
```
S_H/m  →  (1/2) sum_(j≥1) λ_j(1−G_j²),
```
in distribution and first absolute moment, where the G_j are independent standard normals.

Indeed S_H=−sum_v sum_(e<f both incident to v) σ_(v,e)σ_(v,f) is a sum of distinct degree-two Walsh monomials. The wedge sets for different centers are disjoint, because the read graph is simple. For any fixed r, its first r vertex contributions equal (d_j−δ_j²)/2 and the joint normal limit of δ_j/sqrt(m) follows by removing the O(r²) edges internal to the head; the remaining signed sums use disjoint edges. The squared L² contribution of the tail divided by m² is at most d_(r+1)/m, by summing binom(d_v,2) over its centers and using sum d_v=2m. The limit λ_(r+1) tends to zero. The Gaussian series converges in L² because sum λ_j²≤1. Global second moments of S_H/m are bounded by the same orthogonality calculation, giving uniform integrability. Taking r→∞ proves the law, regardless of how many small-degree vertices are present.

## Optimum and rigidity

The limiting mean absolute score satisfies
```
E |(1/2) sum λ_j(1−G_j²)|
 ≤ (1/2) E|1−G²| · sum λ_j
 ≤ 2 φ(1).
```
The last evaluation follows by integrating (1−x²)φ(x) on [−1,1]. Equality requires that the weights sum to one and only one be positive. If two are positive, their independent centered terms have opposite signs with positive probability and the triangle inequality for the absolute moment is strict; the same conclusion for an infinite sum follows by splitting off two terms and bounding the remaining absolute mean separately. Consequently any sequence with max degree ≤(1−ε)m has a strict uniform limiting gap at that ε, by extracting a subsequential head profile. The star's central divergence is a fair walk of length m, giving exactly the single Gaussian-square limit. This also shows arbitrary frozen read motifs cannot compete by distributing a constant fraction of their reads across multiple hubs.
