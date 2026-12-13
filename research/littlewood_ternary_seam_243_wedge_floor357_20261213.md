# Wedge incidence raises the unrestricted ternary floor at 243 rows

Every unrestricted ternary covector seam on 243 rows has **at least 357 zero pairs**. Plain averaging of the 81-row floor 39 only gives 354. Averaging this new five-dimensional bound gives zero fraction at least **119/9801** for every higher rank. No existence at either lower endpoint is claimed.

## A local cost budget controls wedges

A wedge means two distinct zero edges sharing a vertex. In a graph of M zero edges, write τ for its minimum vertex-cover size. On an 81-row seam, we include the harmless isolated infinity vertex and put α=82−τ. The [projective-cap argument](https://github.com/eliottcassidy2000/math/blob/9e12d8fa37c2015d132fb901bcc0171dfd7a0e5a/research/littlewood_ternary_seam_projective_cap_floor39_20261213.md) extracts an induced matching of at least 2τ−M edges whose tensor differences form a cap in the totally isotropic complement of a nondegenerate span of independent-set tensors.

For M≤53 this implies τ≥38. To check it, suppose α≥45. For α=45,…,49 the complement has dimension at most 9 (at α=45 use all 45 independent-set tensors since their Gram is nonsingular). The cap has at most 10 points, but 2τ−M≥66−53=13. For α=50,…,53 the complement has dimension at most 5, so a totally isotropic projective cap has at most two points, against 2τ−M≥58−53=5. For α=54,55 the span can be chosen of dimension 54, leaving no complement, against 2τ−M≥54−53=1.

Use the extracted induced matching of size t≥2τ−M. Its edges have no wedge together. Each extra edge meets at most one matching edge, because the matching was induced. Therefore the wedge count is bounded by
```
W ≤ (M−t) + binom(M−t,2) ≤ binom(2(M−τ)+1,2).
```
This can be used whenever τ is known, even if a near-extremal graph is not itself a matching.

On an affine four-flat F write e_F=M_F−39. For e_F=0 we know its zero graph is a matching, hence W_F=0. When 1≤e_F≤14 we have τ≥38 by the cap refinement, so W_F≤binom(2e_F+3,2). When 15≤e_F≤83 we may use the trivial bound W_F≤binom(39+e_F,2). In both cases
```
W_F ≤ (477/5)e_F.
```
For the first interval the ratio is 2e_F+5+3/e_F and stays below 34. For the second it is e_F/2+77/2+741/e_F, convex, so its maximum on the interval is at an endpoint; at 15 it is 477/5 and at 83 it is smaller.

## A global wedge cannot live in just one four-flat

Now suppose a 243-row board has M≤356 zero edges. Its affine four-flats number 363 and each pair belongs to exactly 40 of them. Therefore
```
Σ_F e_F = 40M−39·363 ≤ 83,
```
and all e_F are nonnegative. The same first-moment count gives M≥354. Every wedge occupies three points of affine span at most two; it is contained in at least 13 four-flats, because that many projective normals annihilate any fixed two-dimensional direction space. For every degree d, binom(d,2)≥2d−3. Applying this to all 243 degrees gives W≥4M−729≥687. Hence
```
8931 = 13·687 ≤ Σ_F W_F ≤ (477/5)·83 = 7918.2,
```
a contradiction. Thus M≥357. Restricting to all affine five-flats in larger ternary address spaces transfers the proportion 357/binom(243,2)=119/9801.
