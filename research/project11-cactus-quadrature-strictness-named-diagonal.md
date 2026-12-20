# The finite cactus quadrature bound is never attainable at unequal optimal widths

Let K>1, and let V_m(K) be the worst cactus price ratio on a cycle with at most m named cheapest-edge classes under the global pairwise cross-ratio bound. The [best m-interval quadrature bound](https://github.com/eliottcassidy2000/math/blob/a6a3391b4e1cc3c4aa884fa1de8050f0af33605f/research/gauss-project11-finite-unequal-price-quadrature-bound.md) is strict:

    V_m(K) < max_(m intervals) left Riemann sum of K^x on [0,1]
    for every m≥2.

This does not prove that the [sharp rotating value for gauged circular matrices](https://github.com/eliottcassidy2000/math/blob/ece38c41824a0fa30478500bdfe9b0bc62584f51/research/gauss-project11-unequal-circular-price-spacing-sharp.md) is the unrestricted finite optimum. The difference arises from the named zero on the diagonal, which independent row quadrature forgets.

## A row must start its quadrature with its own weight

Use the [weighted log-centering](https://github.com/eliottcassidy2000/math/blob/a6aef310cf6a7f7e38a59b208e5d298523341ea1/research/project11-cactus-global-distortion-exact-logarithmic-mean.md) of the compressed square. Denote the positive class weights by ν_i and the centered log matrix by D, so D_ii=0. For row i, replace all nonpositive logarithms by 0 for the upper bound, and put them into one common zero block of mass w₀≥ν_i. Compare the positive coordinates in decreasing order. The weighted triangle inequality applies to every complete prefix among the positive coordinates, giving the rotating comparison values 1−t at their cumulative masses t. Append the zero block, also with comparison value 0, and the last prefix bound still holds: the earlier positive-block inequality is simply retained when adding zero mass. The two weighted functions have the same partition, so these prefix inequalities give the increasing-convex comparison on all intermediate points.

After reversing the order, this is exactly a left Riemann sum with initial interval w₀. Split that first interval into the actual classes in the block, with class i first. Splitting increases the sum because K^x increases. Thus row i is bounded by R_i(ν), the best left Riemann sum with the multiset of lengths ν_j **and first interval forced to be ν_i**. In particular a common bound for all rows cannot independently decide which name supplies the first interval. This is the [atlas's named supporting-face principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) applied to the zero atom.

## An explicit penalty for moving the wrong name to the front

Let Q(ν) be the best Riemann sum without that first-interval constraint. Adjacent intervals of lengths u≥v contribute more in the order (u,v) than (v,u): at left endpoint x the difference is

    K^x · uv · [g(u)−g(v)],       g(t)=(K^t−1)/t.

Thus Q(ν) sorts all widths decreasingly, while R_i(ν) puts ν_i first then sorts the rest. Since g'(t)≥(log K)²/2 for t≥0 by the exponential series, moving i past all larger widths gives

    Q(ν)−R_i(ν) ≥ ((log K)²/2) ν_i ∑_(ν_j>ν_i) ν_j(ν_j−ν_i).

The centering/uncentering trick bounds the original ratio by a tilted weighted average of row bounds R_i. The tilt uses the row means r_i of the normalized logs, which lie in [0,1], so each new weight is at least ν_i/K. Consequently, for any positive prescribed class weights, a valid quantitative bound is

    common/separate ≤ Q(ν)
       − ((log K)²/(2K)) ∑_(ν_j>ν_i) ν_i² ν_j(ν_j−ν_i).

The correction is strictly positive unless the weights are uniform. It is not a claim of the exact optimal correction.

## Strictness at fixed m

The [unrestricted quadrature optimizer](https://github.com/eliottcassidy2000/math/blob/c375318570723e2562acd256a19c0437cd1aee4a/research/project11-cactus-finite-size-quadrature-and-uneven-clock.md) has all interval lengths positive and strictly decreasing when K>1, from its interior recurrence. In particular uniform widths cannot attain that quadrature maximum. For unequal positive weights, the displayed named-diagonal penalty is strictly positive, so no matrix with those weights attains it either. Weight vectors on the boundary have fewer effective classes, and dropping unused columns only makes the matrix upper problem easier; the smaller-size unrestricted quadrature bound is strictly smaller, since splitting an interval gives strict improvement. The normalized matrix space (entries in [1,K], unit diagonal and cross-ratio bound) and the weight simplex are compact. Thus the supremum over finite m is attained there and is strictly below the unrestricted quadrature bound, including after compression of any number of active levels to the m chosen edges. This explains a genuine finite incompatibility even though both bounds approach the same all-depth logarithmic mean. It is a selector pricing statement, not integral descent.
