# Largest-coordinate switching counts higher-full outliers in shorter windows

The [two-core bound](https://github.com/eliottcassidy2000/math/blob/0c92aa93833830a7f7e405a24b9b65f8f47370/research/erdos-higher-full-short-window-two-shell-switch.md) benefits from two named sites; in a shorter window it is better to switch *among all coordinates at one site*. For fixed r≥2, define
```
τ_r = max_(1≤h≤r) (h−1)/(rh+h(h−1)/2).
```
For fixed block length k≥2 and 1≤H≤X, the number of r-full outliers in [X,X+H] retaining at least a 1/Q fraction is
```
≪_(r,k) H X^(-(r−1)/r) Q^((r−1)/(rk))
      + X^τ_r Q^((1−τ_r)/k) (1+log X)^ε_r.
```
Here ε_r=1 precisely when the maximum in τ_r ties between two admissible consecutive h, and is zero otherwise. At r=3 this gives the log-free **O(X^(1/6))** for fixed retained fraction and H≤X^(5/6). At r=3 on the [restricted residue-2 stratum](https://github.com/eliottcassidy2000/math/blob/9f1e120a6812603e450907827ade302fc78bb58c/research/erdos935-higher-full-marked-remainder-support-refinement.md) the one-site estimate is **O(X^(1/8))** for H≤X^(19/24), provided the chosen site has bounded discarded cofactor and no retained remainder 1. The previous two-core estimates can still be better in longer windows.

## One-site estimate with arbitrary named support

Fix the discarded cofactor a and a set of allowed retained nonzero remainders S. The factorization at this site is a∏x_j^(w_j), with one weight w=r for the r-th-power root, and additional weights w=r+s for s∈S. Ignore squarefree and coprimality restrictions to bound the number. Put the positive integers x_j into dyadic shells x_j∼2^(d_j). Use the coordinate with largest d_j as the dependent one. The other coordinates are fixed while the dependent coordinate lies in an interval of length O((H/X)2^(max d_j)). The shell count is therefore at most a constant times
```
(H/X) 2^(Σ d_j) + 2^(Σ d_j − max d_j).
```
The sum of the first terms is O(H X^(-(r−1)/r) a^(-1/r)): sum the free r-th roots first, and use convergence of ∑ x^(-(r+s)/r) for every nonzero remainder coordinate. Equivalently the sum of full box volumes over shells at scale X/a is O((X/a)^(1/r)), since every such box lies under a fixed multiple of X/a.

For rounding, order d_(π₁)≥…≥d_(π_l)≥0. Write g_h=d_(π_h)−d_(π_(h+1))≥0 (last next depth zero) and W_h=Σ_(j≤h)w_(π_j). Then
```
Σ w_j d_j = Σ_h W_h g_h = log₂(X/a) + O_r(1),
Σ d_j − max d_j = Σ_h (h−1)g_h.
```
At fixed h the best prefix picks the h smallest weights, say w_(1)≤···≤w_(l). Thus rounding costs
```
≪ (X/a)^τ (1+log(X/a))^(ν−1),
τ=max_h (h−1)/(w_(1)+···+w_(h)),
```
where ν is the number of prefix lengths attaining the global maximum. Indeed after bounding every nonwinning g_h sum by a geometric series, only the tied maximizing gaps share the one slab-sum constraint; fixing all but one of these gaps determines the last up to O_r(1) possibilities. A permutation with no winning prefix is cheaper by a fixed positive power or can simply be dominated by the same bound. This counts genuine congruence-box rounding rather than treating all rounding variables as available simultaneously.

For the full support the weights are r,r+1,…,2r−1. Comparing adjacent ratios gives the sign of r−h(h−1)/2 at the step h to h+1, hence at most two tied lengths. For r=3 the unique winner is h=3 and τ=1/6. At r=3 with only remainder 2 the weights are 3,5 and τ=1/8.

## Transfer from a site to a block

The [bounded repeated-prime seam](https://github.com/eliottcassidy2000/math/blob/f662cc30ffb42a6cf759c7fa1c5e4f76b8f47370/research/erdos-higher-full-retained-fraction-uniform-count.md) gives ∏a_i≪_(r,k)Q, so one of the k named sites has a≤C_(r,k)Q^(1/k). On each possible site, sum the estimate over these cofactors. The elementary bounds for ∑a^(−1/r) and ∑a^(−τ_r) give the two displayed powers of Q. A prescribed marked site (rather than the smallest one) can use the same single-site estimate whenever its own cofactor is bounded.

Archive transfers: the [exact Mondrian side-coordinate switch](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) motivates retaining one coordinate to absorb the boundary error; [guarded Ferrers allocation](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) motivates keeping named weighted coordinates until after ordering; [exact maximizing CRT phases](https://github.com/eliottcassidy2000/math/blob/283cc805e26a2f9531e2b45749a2e7f65af50c73/research/erdos-adjacent-maximizer-atom-conditioned-gaussian-split.md) separates an active maximizer from the multiplicity caused by ties. The result bounds a short-window count, not all starts.
