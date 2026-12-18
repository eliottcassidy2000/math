# Counting extremizing Hasse subspaces with two circle factors

Combine the [exact two-block weight hierarchy](https://github.com/eliottcassidy2000/math/blob/77b64a2f3035910a10883ac6ce34f7c8173333ea/research/witt-square-rank-staircase-separated-field.md) with the [classification of saturated (2,2) factors](https://github.com/eliottcassidy2000/math/blob/4517be7f9e4e377aae329df49b178fe3501027f9/research/witt-saturated-common-factors-are-disjoint-subfield-circles.md).

Take Q+1>2(s−1)², h=s−2≥1, and dimension m=h²−j with 0≤j≤2h−2. Rank one, if h=1, is included by the degree bound and its attaining norm factors. The number of extremizing m-dimensional subspaces **over F_(Q²)** is
```
[Q²(Q−1)(Q−2)(Q²−2Q−1)/4] · binom(Q²−2(Q+1), j).
```
This also counts their distinct sets of common zeros. In particular there is no extra factor for ordering the two circles or for choosing a polynomial basis of the residual constraints.

## Proof

For m≥2 the hierarchy theorem forces a unique invariant common factor of bidegree (2,2) attaining saturation. For h=1, the extremizing polynomial has bidegree at most (2,2). Multiplying its involution into the argument in the third/fourth weight theorem gives the same conclusion directly: if its gcd with its involute has type (u,u) with u<2, then its graph zeros are at most u(Q+1)+2(2−u)²<2(Q+1). Hence it is invariant and saturated as well.

Consequently the factor consists of two circles disjoint at marked sites and avoiding infinity. There are Q(Q²+1) projective circles, and each has Q(Q−1)(Q−2)/2 disjoint partners. Divide the ordered pair count by two. By transitivity on the Q²+1 projective sites, the fraction avoiding infinity is (Q²+1−2(Q+1))/(Q²+1), giving the bracketed factor.

For fixed circles, the residual space is the subspace of bidegree ≤(h−1,h−1) vanishing at its j common zeros outside the circles. Those j named conditions have rank j by the interpolation argument of the hierarchy theorem, and the kernel already has the required dimension h²−j. Thus the residual subspace is forced. Conversely every such j-set gives an extremizer. No other circle can lie inside the resulting common zero set: a third circle meets the chosen two in at most four sites and can contain at most another j sites, whereas Q+1>4+j (use s≥3, j≤2s−6). So even the zero set, without the polynomial subspace, recovers the two circles and the residual marks.

## The small subline exception resolves exactly

Over F₉, the projective Q=3 case is not covered by the simple "a third circle meets at most four sites" uniqueness argument. There are nevertheless exactly 45 unordered disjoint pairs, and exactly 45 possible complements of two sites in P¹(F₉). Projective transitivity on unordered pairs means each complement is represented equally often, so each is represented **once**. Therefore there are nine affine saturated (2,2) zero sets (the omitted projective pair contains infinity), and each has a unique circle decomposition. This statement is geometric and independent of the separated-field hypothesis used in the weight hierarchy.

These are counts of marked local interpolation subspaces, not a construction of the global comparison.
