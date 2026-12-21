# Forty-one shores are the exact capacity frontier for one-child reparenting

Conditional on a degree-57 Moore graph, [the 1759-tie construction](https://github.com/eliottcassidy2000/math/blob/3616d2f00aaa9093bf1fb98dbfd38c0781d4825e/research/gauss-moore-rado-41-shores-1759-ties.md) jointly selects coordinate pins and matches each to a distinct outside leaf. Taking 42 shores cannot improve that *specific* scheme, even with a perfect moment bound and no reserved exterior shore. This is a counting obstruction, not a limitation on arbitrary depth-six comparisons.

Let b be the number of exterior shores, so 57−b shores form the pruning bank. The full branch-zero leaf space has +7 and −8 dimensions 1672 and 1463. Let U be the branch-zero coordinate subspace on the b exterior shores, of dimension 55b. The dimension k of +7 modes supported entirely on the pruning bank is
```
k = 1672 − 55b + l,
l = dim(E_− intersect U) ≥ 0.
```
Indeed the restriction map from E_+ to U has cokernel naturally isomorphic to E_−∩U, since the two eigenspaces exhaust the full branch-zero space. A coordinate bank retaining full rank must have at least k pins. If each retained pin needs one distinct child among the exterior leaves, there are only 56b possible children (or 56(b−1) if reserving one shore). Thus even without reserve a necessary condition is 1672≤111b. In integers that means b≥16. At b=15, the obstruction is at least 847−840=7 pins without distinct exterior children, even if l=0.

At the feasible boundary b=16, using exactly k pins gives
```
3249 − 56(57−b) + k = 1729 + b + l = 1745 + l
```
before imposing any further repairs. Since l≤14 on the currently selected bank, this is the 1759 construction. In particular **this whole one-exterior-child-per-pin scheme**, for any b, cannot attain 1730 even if its spectral moment bound were made ideal: b must be at least 16. The remaining reductions need a genuinely different mechanism (a bank with nonzero singleton cuts, a projected circuit, some other compensation for unmatched pins, or a different carrier), not just a higher spectral moment on a larger bank.

The distinction mirrors the [October two-comparison Gold Partition witness](https://github.com/eliottcassidy2000/math/blob/b0ca420ec51a61f5ffc713147efa789876602306/05-knowledge/results/gold_heavy_child_20261014j.md): first-stage optimization alone need not leave enough room for its required continuation. Here that obstruction is an exact dimension versus child-capacity count. Numerically, 806 is the sixth-moment upper bound on Moore basis pins and exactly the number of linear extensions in that 14-element poset. The poset's most balanced first comparisons have split 518/288 but fail the two-comparison inequality, while 525/281 can succeed. The numerical equality is an echo, not an implication between the problems.
