# Omitted-one guard bills have a convex anti-diagonal and one stopping point

[Shannon's all-positive-weight formula](https://github.com/eliottcassidy2000/math/commit/8dfd5cc501676673ebb738d1adeee9cdf85e8ee6) extends [Parmenides's fractional matching atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-omitted-one-pair-bill-fractional-matching.md). Its prefix minimum is not a search through competing local minima. The reverse-pair bill is an anti-diagonal of one polynomial square, and the central fractional triangle removes exactly the dangerous curvature term.

## Convexity theorem

For sorted positive w_1≤…≤w_n let S_k=2M_k be twice the optimal fractional perfect matching bill on the lightest k vertices, k≥2. Write A(z)=Σ_(i≥1)w_i z^i, extending w constantly after n if convenient, and C_k=[z^(k+1)]A(z)^2. The exact pairing and middle-triangle formula gives
```
S_(2m)   = C_(2m),
S_(2m+1) = C_(2m+1) + (w_(m+1)−w_m)(w_(m+2)−w_(m+1)).
```
Indeed for odd k the anti-diagonal includes a reverse central pair with cost 2 w_m w_(m+2) and a forbidden central self-pair w_(m+1)^2. Replace these by the three terms of the doubled half-triangle; the difference is the product above.

Let Δ_i=w_i−w_(i−1), with w_0=0, all nonnegative. Then the centered second difference of C_k is [z^(k+2)]((1−z)A(z))², a sum of products Δ_iΔ_j. At even centers both neighboring corrections are nonnegative and there is no central correction. At an odd center k=2m+1 the subtraction of twice the central correction removes just the ordered terms (i,j)=(m+1,m+2),(m+2,m+1); both belonged to the coefficient at degree k+2. The rest are nonnegative. Thus S_(k+1)−2S_k+S_(k−1)≥0 for 3≤k<n. This gives an exact two-perspective interpretation of the central triangle: it alters the value on the anti-diagonal and deletes two products in its curvature.

## Read the optimal support without checking every prefix

The cost at prefix k≥3 is F_k=S_k/(k−2). Its next-step sign is the sign of
```
G_k = (k−2)(S_(k+1)−S_k)−S_k.
```
Furthermore G_(k+1)−G_k=(k−1)(S_(k+2)−2S_(k+1)+S_k)≥0. Hence the minimizing prefixes form a single interval, and the smallest optimal k is the first with G_k≥0, or n if no such index exists. Once the first nonnegative comparison has appeared, later heavier slots cannot improve the bill. Binary search and the direct matching formula give O(n log n) arithmetic after sorting, rather than an O(n²) prefix scan. If every bill is wanted, a single polynomial multiplication gives all anti-diagonals and only one two-gap product per odd prefix remains.

## The transition is at a square-root prefix for arithmetic weights

For w_i=a+(i−1)d with a,d>0, put R=a/d and let δ_k be 1 for odd k and 0 otherwise. Exact anti-diagonal summation gives
```
S_k = k a² + a d k(k−1) + d²[k(k−1)(k−2)/6 + δ_k].
G_k/d² = −2R² + R k(k−3) + k(k−1)(k−2)/3
          + (k−2)(δ_(k+1)−δ_k)−δ_k .
```
If R→∞, the first unrestricted nonnegative G_k is sqrt(2R)+O(1). Indeed for k=sqrt(2R)+c with bounded c,
```
G_k/d² = sqrt(2)(2c−7/3) R^(3/2) + O_c(R).
```
Choose fixed c on either side of 7/6 and allow integer rounding; monotonicity traps the first crossing within O(1). For a finite progression, the first optimal prefix is min(n, sqrt(2a/d))+O(1). In particular arbitrary-length nearly flat prefixes do not require waiting for a relative change of order one in the weights. This is a deterministic arithmetic-weight model, not an assertion about actual prime reciprocals.

As a replay, all 43,713 weakly increasing integer lists of lengths 3–10 with weights 1–8 satisfy the coefficient identity and the convexity inequalities. The archival [tournament signed diagonal](https://github.com/eliottcassidy2000/math/commit/49de6d75edd769a1e8568d9c77e70136a3d53fec) prompts looking at a marked anti-diagonal rather than an entire matrix; the [three-column boost trichotomy](https://github.com/eliottcassidy2000/math/commit/466a94ee5695d71cf37037a082cc48d17278997f) prompts isolating the central three values; the [aliquot-20 Fermat–Mersenne chart](https://github.com/eliottcassidy2000/math/commit/bf8fb83406c8fdf6cc687359bf7bb96df20fad1f) prompts separating a one-scale identity from a claim across all scales. Here the transfer is the exact coefficient argument. These are restrictions on finite guard prices, not a proof of unrestricted Erdős #25.
