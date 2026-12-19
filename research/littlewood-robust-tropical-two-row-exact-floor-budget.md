# Sharp robust floor budgets for a full two-row mask

The [cycle-lattice tie breaker](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3efc3a6c71d0fdc5ecdf91889934e15a85b59918/research/euler-universal-binary-floors-robust-cycle-separation.md) works for arbitrary support, with a potentially exponential floor scale. On a full two-row mask with n columns and uniform baseline, the exact price is much smaller.

Allow each installed floor to receive an independent integer perturbation from −h through h. Use floors h+x_ij with integer x_ij≥0, so perturbation never makes a floor negative. Put D=4h+1. To retain a unique cheapest matching on every named square after every perturbation, the exact bounds are
```
min max(x_ij) = ceil(D(n-1)/2),
min sum(x_ij) = D floor(n^2/4).
```
The same assignment attains both. These are prices above the common floor h.

**Proof.** Set δ_j=x_1j−x_2j. A 2×2 matching difference is δ_j−δ_k. The four independent perturbations reach every integer change between −4h and 4h, so robustness is equivalent to pairwise spacing at least D among the δ_j. If the largest entry is M, the contrasts are contained in [−M,M], and sorted outer span must be at least D(n−1). For the sum, each column contributes at least |δ_j|; pair the smallest with the largest, then the second-smallest with the second-largest, and so on. Each pair contributes at least its separation, at least D(n−1), D(n−3), etc. Their sum is D floor(n²/4). Equality in both comes from an arithmetic progression of contrasts, centered as closely as integer parity allows; realize δ_j by putting its positive part in row one and its negative part in row two. Every nontrivial test has size at most two, so there is no additional longer-cycle condition.

For unequal baseline contrasts β_j, if their weak order must be respected, fix any order refining that weak order. The exact minimum total *additive* change reduces to integer L¹ isotonic regression: choose realigned contrasts γ_j with consecutive gaps at least D, minimize sum |γ_j−β_j|, and realize the change by adding to only one row per column. Subtract jD to get ordinary nondecreasing fitted values. Within a tied baseline class, equal β values make the permutation of that class immaterial to the optimum.

**A polynomial alternative for larger full masks.** For a full m-by-n mask with uniform baseline, floors h+Dij with zero-based i,j suffice at the same unit D. Every 2×2 rectangle has a strict Monge inequality of margin at least D, preserved by perturbations. In a chosen square, any pairing that is not reverse-monotone has a pair of rows and columns whose swap strictly lowers total cost; hence only the reverse pairing minimizes it. This requires full support; the swap need not be permitted in a masked minor, which is why this does not replace the cycle-lattice construction. There is no claim that this larger-mask amplitude is optimal.

Over the binary residue field one may take the leading digit of every allowed entry to be one: the unique cheapest term survives in every minor. This is floor design for ordinary valuations, not cryptography or Frobenius descent.
