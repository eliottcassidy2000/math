# The sharp endpoint budget for any matching-to-rank gap

Extend the [rank-one rectangle fixture](https://github.com/eliottcassidy2000/math/blob/22383af219118a5498ca901fa2c0876d5d334ffd/research/gilbreath-prime2-constant-origin-rectangle-rank-gap.md) and the [joint atom cover](https://github.com/eliottcassidy2000/math/blob/bd66a1859c659a67b0817d44f82a37c26a750923/research/gauss-gilbreath-three-view-joint-high-low-rank-cover.md). In the constant-origin model with one distinct unit entry per endpoint, let the support matching number be m and the actual binary rank be r, with 1≤r≤m. Write m=qr+s, 0≤s<r. The exact minimum number of endpoints with this gap is
```
(r−s)q²+s(q+1)².
```
Disjoint balanced complete rectangles (in fact square blocks) attain it. The same lower bound on nonzero entries holds for every matrix over every field.

## Proof: a triangular minor from a random ordering

Take the m matched rows and m matched columns, and put the chosen matching on the diagonal. If row i has w_i nonzero entries in this submatrix, choose a uniformly random ordering of its column indices. Retain row i exactly when i is first among the w_i indices in its support. Restrict to the retained rows and corresponding columns in that order. Every retained row has zero entries at earlier retained indices and a nonzero diagonal. The retained square submatrix is triangular, so the retained count is at most r, deterministically. Its expectation is Σ_i 1/w_i. Therefore
```
sum_i 1/w_i ≤ r.
```
For a fixed positive integer sum of row weights the reciprocal sum is minimized by weights differing by at most one. Indeed for a<b−1, replacing a,b by a+1,b−1 decreases their reciprocal sum. At weight total (r−s)q²+s(q+1)² the balanced list has (r−s)q rows of weight q and s(q+1) rows of weight q+1, and its reciprocal sum is exactly r. The minimum reciprocal sum is strictly decreasing as the total increases. Any smaller total is impossible. Entries outside the matched submatrix or duplicate endpoint reports can only increase the requisite endpoint count.

For equality, take r disjoint all-one square blocks: r−s of size q and s of size q+1. Each has rank one, and the diagonal realizes the prescribed size-m matching. In the [flat degree construction](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/research/gilbreath-prime2-flat-joint-pascal-mask-and-rank-veto.md), use c=0 and one D=2P(K+t)+P+u per nonzero position (t,u), with m≤P−2 and at least m high rows. The mixed and odd views then have rank r and generic matching rank m each, while the even view vanishes. The degrees are distinct and can be sorted at constant origin.

This gives a quantitative limitation (and a cheap triangular-subminor certificate) for using the generic cover in place of exact binary rank. It is **not** an occurrence theorem for these endpoint configurations on the actual prime route; it does not exclude a first Gilbreath failure.
