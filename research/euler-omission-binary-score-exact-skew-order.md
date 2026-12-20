# The skew tie-break for a binary score is exact at all cutoffs

Combine the [moment tie-break](https://github.com/eliottcassidy2000/math/blob/5db72d0d358171cdc1586292776b0eb6f5779605/research/euler-erdos-omission-conditioning-convex-order.md) and the [positive Laplace kernel](https://github.com/eliottcassidy2000/math/blob/1a4b1b56558699a60ca0fa9435a2c8386ed34b25/research/erdos-omission-information-laplace-positivity.md). For two centered binary conditioning scores of equal nonzero variance, the more negatively skewed score gives strictly larger averaged conditional information at *every cutoff in their common positivity range*, for any two nonblind test reports. This conclusion does not extend merely from equal variance to arbitrary multivalued scores.

Write the score as B∈{−u,v}, u,v>0. Its variance V is uv and its third moment is V(v−u). Set d=u−v and M_d(z)=E exp(−z B). Because −B takes the two roots of x²−dx−V, the transform solves M_d''=d M_d'+V M_d, with M_d(0)=1, M_d'(0)=0. Equivalently
```
M_d(z)=1+V ∫_0^z ∫_0^t exp(d(t−s)) M_d(s) ds dt.
```
On every compact nonnegative z interval, iteration from 1 converges to the unique solution: the k-th iteration increment is bounded by a constant to the k-th power times z^(2k)/(2k)!. Each term is nonnegative and nondecreasing in d, and the first nonconstant term increases strictly in d for every z>0. Thus at fixed V, more negative third moment means strictly larger M_d(z) for all z>0. The same iteration proves joint monotonicity in V and d if both increase, even without a variance tie.

In the exact single-score model averaged conditional information is a positive Laplace integral of M_d(z), so this transform order proves the assertion with no asymptotic expansion. One may also replace one component of an independent fixed bank: the transform of the remaining bank multiplies both sides by the same strictly positive factor. This is a result about the restricted omission incidence model and its exact analytic surrogate.
