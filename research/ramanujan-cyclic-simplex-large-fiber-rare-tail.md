# Every fixed large cyclic simplex fiber threshold has the same rarity scale

For fixed odd prime p and fixed positive integer r, among uniform labelled cyclic tournaments on n=p^e vertices,
```
Pr(the metric has at least 2^(r+1) labelled cyclic charts)
     = exp(−Θ_(p,r)(sqrt(n log n))).
```
In particular reaching 8, 16, or any fixed larger power of two does **not** change the order of the rarity exponent. It may change its constant. This extends the [sharp two-sided ambiguity bound](https://github.com/eliottcassidy2000/math/commit/82ea2d435a87dd8c7c4723a881a4e7b4a469a049), which settles r=1. The upper bound here is immediate from that result. The lower bound must pay for several simultaneous isolates and cannot be obtained by treating their overlapping child-count constraints as independent.

## Simultaneous isolates

Take r consecutive levels J={j,...,j+r−1}. First, in every noncentral parent at depth j−1, require that the p^r grandchildren at depth j+r−1 have a *common* plus count. This explicitly enforces equality at each intermediate parent: its child totals sum the same number of grandchildren, each carrying that same count. Thus no earlier level has an edge to J. The constraint concerns only signs in earlier shells.

Second, for each shell i in J, require every pair of antipodal root cosets entering that shell to be monochromatic (with opposite signs to preserve oddness). This kills all edges originated in J, including those internal to J. These signs are disjoint from those used in the first constraint. Every level in J is now isolated in the exact [lock graph](https://github.com/eliottcassidy2000/math/commit/2a413b3cab44b1f72b70b6016a813f993b7329d9); there is at least one more component if J does not exhaust all e levels.

For L=p^(e−j−r+1), let B_m(L)=sum_a (2^(−L)binom(L,a))^m. The probability of this particular certificate is exactly
```
B_(p^r)(L)^((p^(j−1)−1)/2)
 * 2^(−((p−1)/2) * sum_{i=j}^{j+r−1}(p^(e−i)−1)).
```
The first exponent is the number of independent antipodal noncentral parent pairs. The second factor counts the independent monochromatic root conditions. For r=1 this is the exact single-isolate probability; for r≥2 it is only a sufficient certificate because tying all grandchildren can be stronger than enforcing the individual child equalities. Testing the formula at p=3,e=3,j=1,r=2 gives 8 words out of 8192; indeed two isolates on three vertices force the third and the unique maximum metric fiber has eight charts. At j=2,r=2 its formula again gives 8: a length-one grandchild tape can only be monochromatic. When J is empty no condition is imposed.

A single central atom is ≫ 1/sqrt(L), so minus the logarithm of the certificate probability is O_p(p^(j+r)e + p^(e−j)), uniformly in r. Choose j within one integer of (e−r−log_p e)/2, giving the explicit lower probability exp(−O_p(p^(r/2)sqrt(ne))) whenever r≥1 and e−r−log_p e≥2. For fixed r this matches the earlier upper bound in order. This is a result about uniform arc charts, not uniform distinct metric fibers. It says “at least,” not an asymptotic count having exactly r+1 components.

## What transfers

The shared checkpoint is the **joint** histogram across descendants. The [three-port affine example](https://github.com/eliottcassidy2000/math/commit/85854bd75ed830fad12be7e63e3bb118f95c2d2a) independently shows why only separately measured marginals would miss a compatibility constraint. The [shared-middle Gilbreath estimate](https://github.com/eliottcassidy2000/math/commit/9cc40a8c1b49cb83bb8511467be757013a3a7043) is another exact use of overlapping parents, but has no independent binomial signs or fixed additive descendant counts, so it does not inherit this probability calculation. A useful next test is the leading exponent as r grows, or whether typical large fibers at a fixed threshold have exactly the forced number of components.
