# Prime torsion: the sharp price of multiple holes at height two

Extend the [two-reflection count](https://github.com/eliottcassidy2000/math/blob/7bc3de41a63a6519211fbecd2aff66115a39c413/research/marked-smith-torsion-height-two-reflection-counts.md). Take prime torsion p≥7, a primitive height-zero layer, and required generator heights at least three. Fix the number b of omitted height-two residues with 1≤b≤p−3. Then the minimum possible genus is
```
2p−1+b−floor((p+1−b)/2).
```
If b is even (in particular b≥2), there are **exactly p(p−1)/2** marked monoids at this minimum having b height-two holes. The height-one set is an arithmetic progression, and its doubled sumset forces the entire choice of holes. This counts those monoids whether or not their genus happens to lie in the previously studied two-height band.

## Proof

Let A be the retained height-one set and B the omitted height-two set. Closure requires A+A disjoint from B. The [Cauchy–Davenport and Vosper theorems](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/177D5660FF77C95BCB61CD62F66FB6DB/S0004972700019171a.pdf/div-class-title-on-span-class-italic-k-span-l-span-sets-in-cyclic-groups-of-odd-prime-order-div.pdf) give |A|≤a=floor((p+1−b)/2) (sets of size at most one trivially meet this upper bound). At least p−1 holes at height zero, p−a at height one and b at height two must be paid. To attain equality choose an a-term progression, whose sumset has 2a−1 distinct residues, omit any b residues outside it, and retain every site of height at least three. Closure is then automatic outside the single sum A+A, and the required high generators are included.

For even b, p−b=2a−1, so equality forces precisely |A+A|=2|A|−1≤p−2. As a≥2, Vosper makes A a progression. Its complement of A+A has size b, so is all of B. There are p(p−1)/2 distinct progressions of this length: p starts and p−1 nonzero differences, identified only by reversal. To see no extra multiplicity, normalize A to [0,a−1]. A nonzero shift t intersects A in exactly a−1 points only at t=±1, since a≤(p−1)/2 and the two possible ends of overlap are disjoint ranges of shifts. The direction of any other progression representation would have that intersection size, so only the two reverse descriptions are possible. For odd b, the bound on |A+A| can contain one extra residue; the genus formula holds, but the same rigidity argument is not asserted.

This is an exact genus–hole tradeoff in the cyclic valuation model, not a computation of the integral frame of the released quotient.
