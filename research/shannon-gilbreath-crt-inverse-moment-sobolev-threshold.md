# The inverse moment transport has a sharp Sobolev threshold

Take the order-k and order-l analytic moment readout sets on one sufficiently small fixed-mass cube-spaced prime fiber, with 2≤k<l. Let β=k+1/3 and set

    p_* = 1 + (β−2)/(l−k).

The inverse from the order-l read to the order-k read extends as an absolutely continuous monotone map on the convex hull. It admits a W^(1,p) extension exactly for 1≤p≤p_*, including the endpoint. For quadratic-to-quartic transport the sharp inverse exponent is 7/6. This complements the [optimal flat forward extension](https://github.com/eliottcassidy2000/abstract-structures/blob/e6f5b3f78b03b415cb7907f056e87cee55c5e0b0/abstract-concepts/gilbreath-crt-moment-read-optimal-flat-extension.md). Reflect one read axis if the leading coefficients have opposite signs.

## Upper bound and the endpoint

Linearly interpolate the inverse on every gap of the closed order-l set. This defines a monotone continuous function. Both read sets have Lebesgue measure zero by their known Hausdorff dimensions. The variation of this interpolant is entirely accounted for by the gaps: their images are precisely the gaps of the closed order-k set and their lengths sum to its hull length. Equivalently, integrate the prescribed constant slopes on the gaps to recover the function, proving absolute continuity.

For a gap whose endpoints first fork at residual mass s, let L and M be its lengths in the order-k and order-l axes. The [cross-order metric law](https://github.com/eliottcassidy2000/math/blob/d6ff0ecd35e77681359cb7613d0f6ab523f3c5aa/research/shannon-gilbreath-crt-sharp-cross-order-holder-dictionary.md) gives M≍s^(l−k)L. Its contribution to the integral of |F'|^p is therefore comparable to

    L^p M^(1−p) ≍ s^(-(l−k)(p−1)) L.

Across gaps with the same first-fork node, the lengths L sum to at most the order-k cylinder diameter O(s^β). The node energy budget is O(s^(β−(l−k)(p−1))). At p=p_* this is O(s²). Summing by depth is finite even at equality: at such a node the number of prime children is O(s^(-2/3)/log(1/s)) by Brun–Titchmarsh and each has residual at most C' s^(4/3), so the sum of child residual squares is O(s²/log(1/s)). The weights contract uniformly over sufficiently deep levels. The proof for smaller p also follows by inclusion of L^p on a bounded interval. Gaps at a terminating branch are counted at their first different selected weight in exactly the same way.

## Any extension above the endpoint has infinite energy

Use any fixed positive-width normalized residual band inside the spacing cap, and keep all its primes at every node, as in the [sharp dimension subtree](https://github.com/eliottcassidy2000/abstract-structures/blob/b7036bed9f5c4cd1269f002612db6fbf154989f7/abstract-concepts/gilbreath-crt-full-mass-fiber-sharp-dimension.md). At one node, take intervals between consecutive child cylinders of this subtree. Their union lies in the parent hull but outside all child interiors, so the chosen intervals at different levels are disjoint. Their total length in the order-k axis is ≳s^β: the first to last child centers span that much by the short-interval prime theorem, and the total child diameters are at most O(s^(-2/3)s^(αβ)), which is o(s^β) since β>2. The interiors of these intervals may contain paths outside the subtree, which is immaterial. Any W^(1,p) extension has energy over each interval at least L^p/M^(p−1) by the endpoint constraint and Hölder's inequality. Thus each node costs ≳s^h where h=β−(l−k)(p−1).

When p>p_*, h<2. On this subtree there are ≍s^(-2/3)/log(1/s) children with residuals comparable to s^α. Therefore the ratio of their total h-cost to the parent cost is ≳s^((α−1)h−2/3)/log(1/s), which eventually exceeds two. So the sum of energies on the disjoint intervals diverges. This sharpness uses the full branching supplied by primes in short intervals, not just two paths. It concerns the fixed-mass model, not the optimizer slice or ordinary prime adjacency.
