# The full one-prime fractional layer optimum is a residue-tree flow

The [nearest-cluster criterion](./absolute-shtuka-fractional-layer-nearest-cluster-criterion.md) decides when a particularly simple upper bound is attained. The [ordinary tree pairing](./absolute-shtuka-fractional-layer-sharp-matching-gap-and-prime-tree-price.md) exactly prices ordinary matchings. For the full **fractional** missing-pair problem at one prime there is an exact linear program with **one scalar per residue-tree node**, including cases that fail the nearest-neighbor test. It also reconstructs a common layer law, not just its value.

Take distinct marked integers y_i, N even, and the normalization in which each vertex has total layer-edge weight one. Compress the p-adic residue tree after suppressing unary nodes, while remembering the length ℓ_C of each compressed edge from a parent to its child cluster C. The root is the full set, leaves are individual labels; trailing singleton depths never contribute an internal pair. For a cluster C let t_C be the total fractional edge mass leaving C. A feasible profile is characterized by
```
t_root=0,  t_leaf=1,  t_C≥0;
S_C = Σ_(children D) t_D;
t_C ≤ S_C,   2 t_D ≤ S_C+t_C  for every child D.
```
Then the exact maximum total valuation is
```
max Σ_(nonroot C) ℓ_C (|C|−t_C)/2
```
over these profiles. Divide by N/2 for actual layer probability normalization. The objective is the valuation sum, with log p multiplying it if desired.

## The one-node condition is sufficient

At a node let the child exit masses be a_i and let t be the proposed mass surviving the node. We must match total endpoint mass R=Σa_i−t across different children. Choose cross-matched masses r_i with 0≤r_i≤a_i and Σr_i=R. A fractional matching between child groups with these marginals exists exactly when every r_i≤R/2. Necessity is immediate; for sufficiency, concatenate intervals of lengths r_i on a circle of length R and pair antipodal points. No interval contains both members of an antipodal pair except possibly on a null boundary, and the resulting pair measure has the required endpoint masses. In the case R=0 there is nothing to match.

Such r_i exist iff Σmin(a_i,R/2)≥R, which is equivalent to R≤Σa_i and R≤2(Σa_i−max a_i). To see sufficiency of these two inequalities, if no cap binds use Σa_i≥R; if one cap binds the supply outside it is at least R/2; if two or more bind their caps already sum to R. Replacing R by Σa_i−t gives exactly the displayed conditions. At every node choose and split child exit masses as needed, and implement the resulting child-to-child pair measure using the underlying waiting vertices (fractional masses may be subdivided). Keep the leftover mass named and forward it. At the root none remains, and every edge produced at a node connects distinct children, so its valuation is exactly the depth of that meeting node. Conversely every original layer law supplies such a profile. Summing internal edge mass at each depth gives the objective.

## An integer optimum for the flows, not necessarily for the matchings

The tree-flow feasible region is a projection of the fractional perfect-matching polytope. By the [odd-cycle extreme-point description](./absolute-shtuka-fractional-layer-odd-cycle-height-optimizer.md), every extreme matching consists of single edges of weight one and odd cycles of weight one-half. Across any cut a cycle crosses an even number of times. Therefore **every extreme matching gives integer t_C**, even though its named edge weights can require halves. The projected region is the convex hull of these integer profiles. In particular the displayed linear program has an optimum with integer node flows and an optimal law using only edge and half-edge weights. An integer flow profile is not necessarily realizable by an ordinary perfect matching; the two residue triangles exhibit that distinction.

This proves the single-prime fractional problem without enumerating pair bases or assuming attainability of the nearest-neighbor bound. Different primes generally give different trees and different feasible optimal laws, as in the [marked prime simplex](./absolute-shtuka-fractional-layer-prime-simplex-obstruction.md). The [symbolic quotient chain](./absolute-shtuka-affine-repair-entire-quotient-flag-moments.md) and the [projective prefix energy](./absolute-shtuka-projective-prefix-optimal-pair-energy.md) also distinguish constraints at an overlap from unordered marginals, but neither supplies arithmetic gluing here.
