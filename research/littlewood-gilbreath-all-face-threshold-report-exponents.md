# All face thresholds have a sharp reporting exponent

The [tetrahedron-packing law](littlewood-gilbreath-multiface-threshold-tetrahedron-packing.md) treats “at least r coordinates minimal” up to half the coordinates. Beyond half, the dimension can genuinely drop. For d pinned exponents x_i≥0 under `sum w_i x_i≤T`, write s=d−r so the predicate is “support size at most s”, with 0≤s<d. Then the minimum finite homomorphic alphabet has order
```
Theta(T^k),   k = min(d, 2s+1).
```
The bound holds even if allowed just one odd cyclic alphabet. In particular, with four pins, detecting whether at least three are minimal costs cubic, not quartic. With five pins the exponent sequence as r=1,…,5 is 5,5,5,3,1. Here T is log of the excess-product cap, not the prime cutoff itself.

## Exact finite collision test

For a nonzero candidate kernel vector v, orient it one way and try to make x dense and y sparse with x−y=v. Every such pair is `x=v_++z, y=v_-+z` with nonnegative integral z. Let P,N be the counts of positive and negative entries of v. The orientation requires P≥1 and N≤s: if P=0 then x≤y cannot be dense while y is sparse. Starting with z=0, x needs `L=max(0,s+1−P)` new occupied coordinates. They may come from negative entries of v (which are already occupied in y), and from at most s−N zero entries (which add to y's support). Taking z=1 exactly on a cheapest such choice is optimal. If its cost is c, this orientation gives a collision precisely when
```
max(w·v_+, w·v_−) + c ≤ T.
```
Try both orientations. There are always enough eligible coordinates when P≥1 and N≤s: if L>N, then `L−N≤s−N` and `L−N≤d−P−N`. Thus away from a bounded outer strip, the forbidden differences are exactly those with at least one of their signed supports of size at most s. This optimized test retains the information lost by just testing whether v lies in the full simplex difference body.

## Lower bound: injectivity on every k-coordinate sub-simplex

Take any k coordinate axes and use their legal exponent points with budget T−sum w_i. A nonzero difference is supported on at most k≤2s+1 sites. At least one of its two signed support sizes is therefore ≤s. Orient it so the negative support is small and the positive support nonempty. The finite test above finds a collision at the full cap, because the added cost is at most sum w_i. Therefore any successful report is injective on this shrunken k-dimensional coordinate simplex, which contains Theta(T^k) integer points. On each such coordinate set the same argument in fact imports its simplex-packing critical determinant as an asymptotic lower constant.

## Upper bound: a moment curve separates sparse support

If k=d, report all coordinates. Otherwise choose distinct fixed integers a_i and report the moments `M_j=sum a_i^j x_i` for j=0,…,2s. If x has support S of size ≤s and shares those moments with y, use the polynomial `P(z)=product_(i∈S)(z−a_i)^2` of degree ≤2s. The weighted P-sum of x is zero. Equality of moments makes the P-sum of y zero as well. Since y≥0 and P(a_i)>0 outside S, y has no support outside S. Thus the reports cannot mix the two outcomes. This is exactly the nonnegative exposing-polynomial mechanism behind the moment curve's neighborliness, rather than a full reconstruction of x.

Each moment has range O(T). Put their integer values in a single mixed-radix linear report modulo a product of k odd radices, each larger than twice the absolute range of the corresponding moment. Equality of cyclic reports implies equality of the moments: reduce modulo the first radix to see that the first difference is zero, divide, and repeat. This costs O(T^k) alphabet values, and the [odd-order Kummer calculation](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md) realizes such a report at some auxiliary prime. This settles the exponent in every dimension; the optimal leading constant in the genuinely compressed range is not determined here.
